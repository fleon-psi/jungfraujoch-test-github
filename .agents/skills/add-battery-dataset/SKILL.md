---
name: add-battery-dataset
description: Add, rename or re-reference a dataset in the rugnux battery manifests (open arm from a PDB deposition, in-house against XDS, private locally) - discovery, reference fields, annotations for explainable outliers, the documentation check, and what may never be committed. Use when a new test dataset arrives, when a reference row looks wrong, or when a set should be annotated rather than excluded.
---

# Add a battery dataset

The authoritative procedure is `tools/battery/README.md` "Adding or changing datasets" (and "The
XDS reference d_min", "Kept results"). Follow it; this skill lists the decisions around it.

## Steps

1. **Read natively.** Rugnux reads HDF5, miniCBF, cbf.gz, marCCD, SMV and more as they are; never
   convert a public dataset to HDF5 for the battery. The open arm exists to prove public data is
   processed as is. (A reader deciding by facility rather than by file contents is a design
   defect, not a workaround.)
2. **Open arm:** dataset dir named by PDB code under the open data root; `battery.py discover`
   (`--refresh` to see disagreements); add the row to `open.json` with the deposited `sg`, `sgno`,
   `cell`, `dmin`, tags, `wavelength`; `"pinned": true` when the sweep choice was deliberate; record
   source and DOI in `docs/EXTERNAL_TEST_DATA.md`; run `python3 tools/battery/doc_check.py` until it
   passes. Small molecules carry `cod`.
3. **In-house / private:** add `id`, `input`, tags (`"expect": "no_lattice"` for a control), then
   `battery.py refs --arm <arm> --write` to fill `ref` from the `CORRECT.LP` beside the input. A
   hand-measured reference goes in `ref_override`.
4. **Renames:** `battery.py remap --arm <arm> MAP.json --write`; aliases keep old runs comparable.
5. Changing a manifest is **its own commit**, and the baseline is re-run with it before any
   comparison (README "Protocol").

## Annotate, never exclude

An outlier with an explanation stays in, with its numbers, and the explanation printed beside it:

- `reference_mismatch` - the frames are not the crystal the deposited data came from (checked
  independently, e.g. XDS on the same frames); a deposited cell that is 2 % off *for these images*
  is a reference-row fix, never a looser cell tolerance in rugnux.
- `note` - the crystal itself explains the result (split, multi-grain).
- `unscored` - the reference is known wrong.
- `ref_alternatives` (with `why`) - two defensible answers (enantiomorphs and the undecidable pairs
  go through `sgequiv.py`, not a string compare).
- `args` + `args_why` - only for files that misdescribe the experiment in a way rugnux is not meant
  to detect (a placeholder distance from a retired acquisition system, frames after the shutter
  closed); keep them to what the XDS reference itself was given.

## What may be committed

Open-arm PDB ids with their deposited values, the five standard test proteins and the no-crystal
controls with their in-house XDS references. Nothing from the private arm: not names, paths,
cells or statistics, in manifests, docs, commits, branch names or reports.
