# Split runs: time points, pump-probe, dark and light

A time-resolved or pump-probe experiment records several states of one crystal population in one
collection: dark frames and light frames, or a series of delays. A difference map between two of them
needs two merges whose only difference is the frames they were made from. Processed one state at a
time, every state gets its own geometry refinement, scaling model, error model and resolution cut. Each
of these can be the best fit for its own state and still differ from the next state's by more than the
few-percent change the difference map is looking for.

A **split description** tells rugnux which images belong to which state ("group"). The whole collection
is then processed as **one run**: one geometry, one mask, one integration and one scaling of every frame
against the merge of all of them. Only the final merge is done per group, and every group is merged with
the same error model. The groups then differ by their frames only.

```{contents} On this page
:local:
:depth: 2
```

## Running

The description is a JSON file that also names the input files, so it is the whole input:

```
rugnux -o tr -C 79,79,38,90,90,90 -S P43212 experiment.json
```

It is recognised by its `.json` ending and is the **only image input**: a second image file beside it is
refused (`A split description (.json) is the only image input: the files it names are the run's`). Other
options work as for any stills run. The file paths in the description are relative to the directory of
the JSON file, so the description can sit next to the data.

The run writes what a stills run writes for all frames together (`tr.mtz`, `tr.cif`, `tr.hkl`, `tr.ins`,
`tr_crystfel.hkl`/`.hkl1`/`.hkl2`, `tr_report.txt`, ...) and, beside it, one merge per
group: `tr_<group>.mtz` and `tr_<group>.cif`. The group merges come in these two formats only; the
SHELX and CrystFEL files and the report are of the merge of all frames, and `tr_unmerged.mtz` (written only
with `--export-unmerged`) holds the observations of all frames; no group gets one of its own. With a model (`--model`), each
group also gets its maps and refined model, and every other group its difference map against the
reference group, the first unless `reference` names another ([With a model](#with-a-model)).

**Stills only.** The files of a description are one stills run: they must share the detector, wavelength,
distance and beam centre, and they are never split by geometry into runs of their own, as several plain
inputs under `--force-still` are ([Inputs](RUGNUX_CLI.md#inputs)). A rotation dataset given with a
description is processed and merged as one run, with a warning (`The groups of the split description
are merged for stills only; this rotation run writes the merge of all its frames`) and no group files.
With `--force-still` it is a stills run, and the groups are merged.
A split description is read from stored files only: with `--simulate-live` it is refused.

**`-s`, `-e`, `-t`** (`--start-image`, `--end-image`, `--stride`) choose which images are processed, as
on any `--mode mx` run (`--mode scale` refuses them), and change nothing in the description: an image number in a rule is always the image's
number within its file, whatever the run starts at or steps by. The log's `Split: group <name> has <n>
images` counts the images of the files; the group's `frames merged` are of those that were processed.
A group none of whose images were processed is skipped at writing (below).

## The description

```json
{
  "files": [
    { "path": "dark_run_master.h5",
      "assign": [ { "group": "dark" } ] },

    { "path": "pumpprobe_*_master.h5",
      "assign": [ { "group": "dark",  "stride": 2, "offset": 0 },
                  { "group": "light", "stride": 2, "offset": 1 } ] }
  ]
}
```

| Key | Type | Meaning |
|---|---|---|
| `files` | list, required, at least one entry | The input files, in the order they are read |
| `reference` | string, optional | The group the difference maps are made against ([The difference map](#the-difference-map)); default: the first group |
| `files[].path` | string, required | One file, or several with `*`, `?` and `[...]` in any part of the path, relative to the description's directory |
| `files[].assign` | list, required, at least one rule | The rules an image of the file is matched against, in order |
| `assign[].group` | string, required, not empty | The group an image the rule takes goes to; may hold `{cell}`, `{event_code}`, `{file}` |
| `assign[].images` | string or list, optional | Image numbers the rule is limited to (below) |
| `assign[].stride` | integer ≥ 1, optional, default 1 | With `offset`: every `stride`-th image from `offset` |
| `assign[].offset` | integer ≥ 0, string or list, optional, default 0 | One offset, or several as ranges (below) |
| `assign[].cells` | list of integers ≥ 0, optional, not empty | JUNGFRAU storage cells the rule is limited to |
| `assign[].event_code` | object `{"mask": m, "value": v}`, optional, both required | XFEL event-code bits the rule is limited to |

No other key is allowed at any level: a misspelt key (`"strde"`), or a key in the wrong place, is an
error naming it (`unknown key "strde" in files[0].assign[1]`), as is a missing `files`, `path`,
`assign` or `group`, an empty `assign` or `cells`, a `stride` of 0, a negative number, a range whose end
is before its start, or a placeholder that is not one of the three. Every message starts with
`Split description:`, and the run stops before any image is read.

- **`path`** names one file, or several with wildcards: `*` (any run of characters), `?` (one character)
  and `[...]` (one character of a class: `[0-9]`, `[abc]`, `[!0-9]` or `[^0-9]` for any but those).
  Wildcards can stand in any part of the path, directories included, as in a shell:
  `/data/beamtime/*/run[0-9]_process.h5` or `*/*/*_process.h5`. A wildcard never crosses a `/`. The
  matching files are taken sorted by their full path. Only the path as written is a pattern, not the
  directory of the description it is taken relative to. A path that matches no file
  (`Split description: no file matches <path>`), or names something that is not a file, is an error.
- **The files are read in the order of the entries.** A file matched by two entries belongs to the first.
- **Each image goes to the first rule of its file's entry that takes it.** An image no rule takes is in no
  group: it is still processed, scaled and merged with everything else in `<prefix>.mtz`, but it is in
  none of the group merges. The log reports how many images each group has and how many are in none.
  A description that puts no image into any group stops the run (`The split description puts no image
  into a group`).
- **One group per image.** To look at the same data split another way, re-split it (below) rather than
  putting an image into two groups.
- **Comments** (`//` and `/* */`) are allowed in the file.

### Rules

A rule has a **`group`** name and any number of conditions. All the conditions of a rule must hold for
an image to be taken by it; a rule without conditions takes every image that reaches it.

| Condition | Takes an image when | Example |
|---|---|---|
| `images` | its number is in the list; numbers count from 0 within the file (for the files an XFEL pipeline writes and XTC streams as well, each file its own) | `"0-999, 2500"` or `[0, 5, "10-19"]` |
| `stride`, `offset` | its number is at least `offset` and (number − `offset`) is a multiple of `stride`; `offset` defaults to 0. With a range of offsets, the same for any offset of it | `"stride": 16, "offset": 3` or `"offset": "0-3"` |
| `cells` | the JUNGFRAU storage cell it was recorded in is in the list | `"cells": [0, 1, 2, 3]` |
| `event_code` | (event code AND `mask`) equals `value` | `"event_code": {"mask": 8, "value": 8}` |

- **`images`** is for patterns known only from a log: the laser fired by its own clock, a list of shots,
  a range to leave out. It is one string of numbers and `first-last` ranges separated by commas, or a
  list whose items are numbers or such strings; both ends of a range are included.
- **`stride`/`offset`** is for a fixed pattern in the image sequence, such as every second image pumped.
  `offset` is where in each period of `stride` images the rule's images are: a number, or several written
  as `images` is - a string of numbers and `first-last` ranges (both ends included) separated by commas,
  or a list of numbers and such strings. `"stride": 16, "offset": "0-3"` takes the first four images of
  every sixteen (0-3, 16-19, ...), `"offset": [0, "8-9"]` images 0, 8, 9, 16, 24, 25, ... A range at
  least `stride` long takes every image from its start.
- **`cells`** reads the storage cell rugnux finds recorded per image in a Jungfraujoch-written file. The
  detector fills its cells in its own order (with 16 cells: cell 15 first, then 0, 1, ... 14), so the
  rule uses the detector's cell numbers, not the image position. Several files read as one run record
  the cells only where every one of them does.
- **`event_code`** reads the per-image event code of an XFEL file. Which bit is the laser is a facility
  convention, so the mask has to be given.

`cells`, `event_code`, `{cell}` and `{event_code}` on a file that records no storage cell or event code
are an error, not "no group" (`<file> records no storage cell for its images, so "cells" cannot be used
for it`). Some older files store the storage cells only as interleaved data files. These are read with
`stride` over the interleaved images instead: with 16 cells, image *i* of the master is `offset` = *i*
mod 16.

### Group names

The `group` name is used for the output file names (`<prefix>_<group>.mtz`), so it should be a plain
word. A name that would give two outputs the same file (`maps`, or `light_diff` beside `light`) stops the run
before any image is processed. The groups are numbered in the order their first image is read, which is the order the log and
the output list them in. A name can contain placeholders, which make one rule produce many groups:

| Placeholder | Becomes |
|---|---|
| `{cell}` | the storage cell number |
| `{event_code}` | the event code |
| `{file}` | the file name without its directory, extension and a trailing `_master` |

For example, a series of 16 storage cells where cells 0-3 are the dark reference and cell 15 is not
used:

```json
{
  "files": [
    { "path": "run*_master.h5",
      "assign": [ { "group": "dark",   "cells": [0, 1, 2, 3] },
                  { "group": "unused", "cells": [15] },
                  { "group": "cell{cell}" } ] }
  ]
}
```

This writes `<prefix>_dark.mtz`, `<prefix>_unused.mtz` and `<prefix>_cell4.mtz` to `<prefix>_cell14.mtz`.
Images in a group still go into `<prefix>.mtz`, so a group that is to be left out of the overall merge
too has to be left out of the run (with `images`, or by not listing its files).

## A worked example

A dark run and a pumped run, written as two files beside the description `experiment.json`, with every
image of the first dark and every image of the second pumped:

```json
// experiment.json
{
  "files": [
    { "path": "dark_master.h5",      "assign": [ { "group": "dark" } ] },
    { "path": "light_1ps_master.h5", "assign": [ { "group": "light" } ] }
  ]
}
```

```
rugnux -o tr -C 79,79,38,90,90,90 -S P43212 experiment.json
```

The log says what was read and how it was split, then, after the merge of all frames, how each group
merged:

```
Split description experiment.json: 2 input file(s)
Input 1: 20000 images from dark_master.h5, images 0-19999 of the run
Input 2: 20000 images from light_1ps_master.h5, images 20000-39999 of the run
Split: group dark has 20000 images
Split: group light has 20000 images
Split: 0 images are in no group
...
Group dark: 4312 frames merged, 10234 unique reflections to 1.90 A, completeness 99.8%, CC1/2 97.5%
Group light: 4105 frames merged, 9617 unique reflections to 1.95 A, completeness 99.7%, CC1/2 96.9%
```

The run leaves these files (the usual files of a stills run, and the two group merges):

```
tr.mtz  tr.cif  tr.hkl  tr.ins          the merge of all 40000 images
tr_crystfel.hkl  tr_crystfel.hkl1  tr_crystfel.hkl2
tr_report.txt  tr_plot.txt  tr_log.txt
tr_dark.mtz   tr_dark.cif             the merge of the dark group, to 1.90 A
tr_light.mtz  tr_light.cif            the merge of the light group, to 1.95 A
```

The difference map is then `tr_light.mtz` against `tr_dark.mtz`, to 1.95 Å (below). Had the pumped run
alternated dark and light shots instead of holding them in separate files, its entry would carry the two
`stride: 2` rules of the first example above, and the dark shots of both files would be one group `dark`.

## What is shared and what is per group

Shared by every group, done once on all the frames:

- the detector geometry and its refinement, the pixel mask, spot finding and integration settings;
- indexing and the crystals' cell, and the resolution of the indexing ambiguity where the symmetry has one;
- the scale of every frame, fitted against the merge of all frames;
- the partiality post-refinement and the rocking-width model;
- the error model (its `a`, `b`, `c` terms) of the overall merge, which every group's sigmas are made with;
- the anisotropy that the amplitudes' French-Wilson prior uses;
- `-A` (each group's merge keeps the Bijvoet hands apart as the overall merge does) and a manual
  `--scaling-high-resolution`, which cuts every group at the same place.

Per group:

- the merged intensities and their sigmas (`IMEAN`, `SIGIMEAN`) and the amplitudes (`F`, `SIGF`);
- the resolution cut, where the group's own CC1/2 falls off. A group with fewer or weaker frames than
  the others ends coarser; written to the cut of the overall merge, it would carry shells of noise into
  a difference map;
- the merging statistics of the group - frames merged, unique reflections, resolution, completeness,
  CC1/2 - in one log line per group (above) and, with the shell table, in the group's mmCIF. The report
  (`<prefix>_report.txt`) has no per-group keys: its statistics are those of the overall merge.

A group with no merged frames, or too few to merge, is not written: the log says so with a warning
(`Group <name> is not written: ...`), and the overall merge and the other groups are written as usual.

A frame is scaled against the merge of all groups, not of its own group. A local change in a few
percent of the structure factors moves a frame's scale by almost nothing, so one group does not pull
another; in exchange, every frame is scaled against a reference many times stronger than its own group
would give.

## With a model

Given `--model`, the model is placed and refined against the merge of all frames as in any run
([Validating against a model](RUGNUX_ADVANCED.md#validating-against-a-model-rugnux---model)). Each group is
then taken against the same placed model:

- `<prefix>_<group>_maps.mtz`: the placed model's maps on the group's merge;
- `<prefix>_<group>_refined_model.cif` (and `.pdb`) and `<prefix>_<group>_refined_maps.mtz`: the placed model
  refined against the group's merge, from where it was placed, as the model of all frames is. Every group
  is refined with the same settings and the same free set (that of the merge of all frames), so the
  groups' models differ by their data only. `--no-refine` leaves these out.

The log gives each group's R-work and R-free, before and after its refinement. Where the model chose
another merge than the groups' (the twin hypothesis' `<prefix>_mr`), the groups get no maps or models, and
the log says so. `--mode scale` with a description and `--model` does the same - the model placed and refined against
the merge of all frames as `--mode mx` places it, then each group's maps, refined model and
difference map - so a re-split gets the groups' models without a re-integration.

### The difference map

The **reference** group (the dark state) is the one the description's top-level `reference` names:

```json
{
  "reference": "dark",
  "files": [ ... ]
}
```

Without `reference` it is the first group - the group of the first image read. A `reference` that is no
group of any image stops the run before any image is processed (`Split description: the reference group
"drak" is not a group of any image (the groups: light, dark)`). Every other group gets an isomorphous
difference map against the reference, `<prefix>_<group>_diff.mtz`:

- the reflections both merges hold, so the map is to the coarser of the two cuts;
- F of the group scaled to F of the reference in 20 resolution shells of equal reflection count (the ratio
  of their sums);
- the difference F(group) - F(reference) on the phases (`PHIC`) of the reference group's model: the model
  refined against the reference's merge, or the placed model under `--no-refine`;
- columns `DELFWT`/`PHDELWT` (a map program draws them as a difference map), `F_LIGHT` (the group's F,
  scaled) and `F_REF`.

The log lists the map's peaks of each sign, the ten highest and the ten deepest from 3 sigma, in units of
the map's rms over the cell, with the model atom nearest to each, as the anomalous peaks are listed:

```
Difference map light - dark: 71197 common reflections to 1.94 A, R_iso 0.083, phases of the refined model
Difference map light - dark: peak +11.8 sigma at 23.88 17.12 -54.84 (1.70 A from C4' LIG C401)
...
Difference map light - dark: peak -14.3 sigma at 25.82 17.72 -56.77 (0.42 A from O3' LIG C401)
...
Difference map of the two halves of dark (the null): 65566 common reflections to 1.99 A, R_iso 0.057; highest peak +4.8 sigma, deepest -4.9 sigma
```

**The null.** The reference's frames are also merged as two halves, alternately in the order they were
read (`Group dark_half1`, `Group dark_half2` in the log; no files), and the same map is made between the
two. Nothing changed between them, so its highest and deepest peaks are what the noise and the
systematic errors of these data reach in a map of this cell and resolution. A peak of the difference map
well beyond them is a change of structure; one within them may be noise. The halves have half the frames
each, so the null's absolute noise is larger than the difference map's; read in sigma, the two are
compared on what matters, the largest excursion of a map that holds no signal.

**The cells.** Both merges are written, and the map made, on the cell of all frames, so the map is in the
reference's fractional coordinates. The log gives each group's own cell, the median of the cells refined
for its merged frames (`Group <name>: cell ...`), and how far a cell change of the two groups moves an atom
in the map: a relative change e moves an atom at a distance r from the model's centre by about e·r (`... moves
an atom of the model by up to 0.09 A in the map`). Where that is a sizable part of the movements looked for,
or of the resolution, the map shows paired peaks along the model's surface that are not a change of
structure; a cell change between groups that were collected apart in time can also be the geometry's
(a drift of the detector distance or the wavelength) rather than the crystal's.

## Difference maps from the files

Make difference maps from the group merges of one run, for example `<prefix>_light.mtz` against
`<prefix>_dark.mtz`. Use the intensities (`IMEAN`, `SIGIMEAN`) and let the map program convert them,
or use `F`, `SIGF` from the same run; do not mix columns from different runs.

Merging statistics such as CC1/2 or R-free say almost nothing about whether a difference is
preserved: they are dominated by what the two states have in common. A simple check is a **null
map**: split the dark frames into two groups (`stride: 2` over the dark images) and make the same map
between them. A real light-minus-dark feature should stand well above anything in the null map.

Two groups can end at different resolutions; make the map to the coarser of the two.

## Re-splitting without re-integrating

`--mode scale` takes a description too. Its `files` then name `_process.h5` files, and image numbers
are those within each `_process.h5`:

```
rugnux -o tr --write-process-h5 experiment.json            # integrate once
rugnux --mode scale -o tr2 resplit.json                     # resplit.json names tr_process.h5
```

The frames are scaled together again and merged per group of the new description, in seconds to
minutes instead of a re-integration. A `_process.h5` written from several input files numbers its
images in the order they were read, so `images` and `stride` refer to that order. `cells` and
`event_code` work only where the `_process.h5` records them per image. In `--mode scale`
`-s`, `-e` and `-t` are refused: every frame of each `_process.h5` is re-merged, and the description's
rules are what choose frames.
