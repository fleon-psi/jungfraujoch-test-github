# AlphaFold molecular replacement scan of the open arm, rc175 3be5dcaac (2026-10-16)

Binary `/data/tmp/rc175-metal-merge/build/rugnux/rugnux` (reports git e25876055 = 3be5dcaac in code; Release, `-march=x86-64-v3`, CUDA, RTX GPU). Every open-arm set with an AlphaFold DB model: the 165 sets of the 10-11 survey (same set list and UniProt mapping, `afmr2/survey.py sets()`; models with their PAE JSON beside them from `/data/tmp/afmr4/afpae/`) plus 5cc8 (UniParc model AF-A0A0D5YC82), 6wzo and 7n0i (full-length nucleoprotein AF-0000000365840321) = **168 sets**. In-house sets were left out (the 10-11 counts include 28 of them; the comparison below uses only the 165 open sets both runs have).

**Command** - what a user would run, the battery's own open-arm command with the AlphaFold file as the model: `rugnux -o p --no-export-unmerged --model <AF-model.cif> <input>`. (`--af-model` no longer exists; `--model` with a prediction goes straight to MR, `--mr` would skip the rigid-body try first, which a prediction skips anyway.) Driven through `battery.run_sets` with the timing benchmark's `timing.check` per set (scratch driver `/data/tmp/afscan-3be5dc/afscan.py`, not in the repo), every rugnux behind the GPU lock. Run dir `/data/tmp/afscan-3be5dc/runs/20261016-1026_e25876_afscan-full/` (results.json, report.md).

**Verdicts** (`post.py`, `classified.json`):
- **GREEN** - MR placed the model (MR_SPACE_GROUP present), MR_SPACE_GROUP is the deposited group with its hand, timing.py's placement CC (|F|^2 of the placed model against the deposited model's, 10-4 A, shell-normalised, best over reindexing operators; `p_mr_model.pdb` where MR chose another group than the answer) >= 0.30, R_FREE <= 0.50.
- **PLACED_WEAK** - right group, placement CC below 0.30, but the placement is confirmed in real space (`rscheck.py`: the placed copy's CAs within 3 A of a deposited chain's after a symmetry operation and an allowed origin shift, checked by hand for each). The CC limit is missed because the model, not the placement, is poor (the same model turned 45-120 deg scores at most 0.07).
- **PLACED_RFREE** - right group, CC >= 0.30, R-free just over 0.50.
- **RED_WRONG** - placed, but wrong group or hand, or a placement that does not hold in real space.
- **UNDECIDED** - MR refused to choose; **NOT_PLACED** - nothing placed; **FAILED** - rugnux stopped with an error.

## Summary

| group | sets | GREEN | PLACED_WEAK | PLACED_RFREE | RED_WRONG | UNDECIDED | NOT_PLACED | FAILED |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| single | 52 | 39 | 3 | 2 | 0 | 0 | 6 | 2 |
| multi | 89 | 57 | 1 | 1 | 0 | 4 | 25 | 1 |
| partial | 27 | 6 | 1 | 1 | 0 | 4 | 15 | 0 |
| **all** | 168 | 102 | 5 | 4 | 0 | 8 | 46 | 3 |

- **No wrong space group or hand in 111 placements.** All 111 placed models are in the deposited group with its hand. In real space (`copies.json`) every one has a copy on a deposited chain: >= 79% of CAs within 3 A for all but 8xtf (57%, median 2.7 A; a domain has moved).
- **One wrong placement inside a GREEN: 9o0h** (partial; the deposited model is one chain, a fusion, `P41212,Q13470`). The 72-residue PAE domain was placed **3 times**. Copy B is right (100% of CAs within 3 A, 0.26 A). Copies A and C are not on any deposited copy of that domain (10% and 8% of CAs within 3 A, about 9 A off), so they sit in the other domain's density. It passes every check (CC 0.503, R-free 0.431) because the right copy carries it. It is the only set where more copies were placed than the deposited model has. Otherwise copies placed = deposited for 93 sets and fewer for 17, never more.
- **3 FAILED, all GPU-only crashes after MR, a regression** (all three were GREEN on 10-11): 8sqo, 8v4o and 9zmu stop with `Processing failed: Trying to reverse singular matrix. Column 0 is zeroed.` straight after the MR step, in the output pass. That text is GEMMI's `jordan_solve` (`gemmi_gph/gemmi/levmar.hpp`), which rugnux calls from the model-scale Levenberg-Marquardt fit (`image_analysis/structure_refinement/ModelScaling.cpp` / `ModelScaleGPU.h`). It reproduces on a re-run of 9zmu. With `--no-gpu`, 9zmu finishes with the right answer (ENANTIOMORPH P 65 2 2, R-free 0.377), so the fault is in the GPU path. The likely origin is the GPU scale fits of model validation (gpu-modelval merge 9cb19753c), which came after the 10-11 survey; that survey also replayed MR on stored merges and never ran this output pass. All three sets have candidates whose R-work/R-free come out NaN (heavy clash, or `refined nan` on further copies). Scratch: `/data/tmp/afscan-3be5dc/rerun_9zmu/`.
- **MR time**: median 0.91 s, max 10.78 s (7qij, 54-chain partial complex; then 4mtk 9.1 s, 9v16 8.6 s, 5lzl 5.3 s), 228 s summed over 165 sets. rugnux wall per set: median 16 s, max 82 s. All 168 runs took 3228 s of rugnux wall in total. The run itself took 55 min (10:26:54-11:22:04), including the waits for the GPU lock.

## Comparison with the 10-11 survey (`afmr4/table_dev8.txt`, 165 open sets)

The 10-11 survey replayed MR on stored merges (`jfjoch_mr_replay`) and its GREEN meant only "placed, in the deposited group". It applied no placement CC and no R-free limit. "Placed in the right group" below is that same criterion.

| group | 10-11 GREEN | now placed in the right group | of which GREEN now | 10-11 not placed | now not placed | 10-11 UNDECIDED | now UNDECIDED | 10-11 RED_WRONG | now RED_WRONG | now FAILED |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| single | 45 | 44 | 39 | 7 | 6 | 0 | 0 | 0 | 0 | 2 |
| multi | 57 | 58 | 56 | 24 | 24 | 5 | 4 | 1 | 0 | 1 |
| partial | 9 | 8 | 6 | 14 | 14 | 3 | 4 | 0 | 0 | 0 |

Measured the way the 10-11 survey measured, nearly nothing moved: 110 sets are placed in the right group now, against 111 then. Under the stricter definition used here, 101 of those 165 sets are GREEN.

**GREEN on 10-11, not GREEN now (13):**
- **Crash (regression, see above):** 8sqo, 8v4o, 9zmu.
- **Now UNDECIDED, from a rule added since 10-11:** 9i0a (was SPACE_GROUP P 21 2 21) and 6z9g (partial, was AGREES P 1 21 1). Both are now `UNDECIDED: <group>'s placement and its move by half the tNCS vector fit alike`, the tNCS half-vector check of af796d0a6 / c6912e2a0. The decision is the same that 10-11 called right; rugnux now declines it.
- **Same decision as on 10-11; only the stricter checks fail them:**
  - PLACED_WEAK 5jvn, 6ukf, 8xtf, 9e2t: CC 0.18-0.29 against a null of <= 0.07, confirmed in real space.
  - PLACED_RFREE 6hwj (0.501), 8u0i (0.504), 9ig7 (0.506), 9sl0 (0.510).
  - None of these is a change in rugnux.

**Not GREEN on 10-11, GREEN now (3), plus one placement:**
- 6o2h: NOT_PLACED -> AGREES P 1 (CC 0.663). P1's first copy is now judged by its orientation (af796d0a6).
- 9w3y: UNDECIDED (P 21 21 21 vs P 21 2 21 within 0.03 in R-free) -> AGREES P 21 21 21, 4 copies (CC 0.727). This is the R-free tie now decided on every reflection (6cdc063b4).
- 2wnq: RED_WRONG (AGREES C 2 2 21) -> TWIN_SUBGROUP P 1 21 1 (CC 0.835). Not a change in rugnux: the 10-11 replay used the old merge, and the afmr4 full run was already right.
- 7q6j: UNDECIDED -> PLACED_WEAK. The same tie rule chose P 21 21 21 by 9.6 standard errors. Only 1 of the 2 deposited copies was placed, which is why the CC is 0.193 and R-free 0.531. The placed copy is right: 80% of CAs within 3 A of chain A, origin shift (0, 1/2, 1/2).

Other moves: none between NOT_PLACED and UNDECIDED. NOT_PLACED is 6 single / 24 multi / 14 partial, the same sets as on 10-11 apart from 6o2h. The three sets new to the scan: 5cc8 GREEN (SPACE_GROUP P 2 21 21 = deposited P 21 21 2, 2 copies, CC 0.762, as afmr4's full run found); 6wzo and 7n0i NOT_PLACED.

Where the battery's own answer is wrong and MR corrected it (GREEN through MR): 3r6o (answer I 41 2 2 -> TWIN_SUBGROUP I 41), 4bwl and 2wnq (C 2 2 21 -> TWIN_SUBGROUP P 1 21 1), 5cc8 (P 21 21 21 -> SPACE_GROUP P 2 21 21).

## Per-set table

Placement CC is on `p_model.pdb`, or on `p_mr_model.pdb` where marked "(mr model)". "null" is the highest CC of the same model turned about its centroid, computed only for CC < 0.30. "copies placed (right)": MR_COPIES, and in brackets how many of them lie on a deposited chain in real space. R-free is the report's R_FREE. Wall is rugnux's own WALL_TIME.

| set | group | copies exp. | copies placed (right) | MR decision | MR space group | deposited | placement CC | CA within 3 A (best copy) | R-free | MR s | wall s | verdict | 10-11 |
|---|---|---:|---:|---|---|---|---:|---:|---:|---:|---:|---|---|
| 11if | single | 1 | 1 (1) | ENANTIOMORPH | P 43 | P 43 | 0.699 | 1.00 / 0.36 A | 0.404 | 0.33 | 7 | GREEN | GREEN |
| 3inp | single | 1 | 1 (1) | AGREES | F 41 3 2 | F 41 3 2 | 0.721 | 1.00 / 0.33 A | 0.404 | 1.45 | 20 | GREEN | GREEN |
| 3p85 | single | 1 | 1 (1) | AGREES | P 63 2 2 | P 63 2 2 | 0.644 | 0.96 / 0.46 A | 0.449 | 1.00 | 9 | GREEN | GREEN |
| 3r6o | single | 1 | 1 (1) | TWIN_SUBGROUP | I 41 | I 41 | 0.601 (mr model) | 0.98 / 0.45 A | 0.384 | 0.46 | 5 | GREEN | GREEN |
| 5epe | single | 1 | 1 (1) | AGREES | F 2 3 | F 2 3 | 0.690 | 1.00 / 0.43 A | 0.434 | 0.71 | 16 | GREEN | GREEN |
| 5f6m | single | 1 | 1 (1) | AGREES | P 21 21 21 | P 21 21 21 | 0.906 | 0.89 / 0.26 A | 0.338 | 0.59 | 6 | GREEN | GREEN |
| 5jk4 | single | 1 | 1 (1) | AGREES | P 1 21 1 | P 1 21 1 | 0.946 | 1.00 / 0.15 A | 0.341 | 0.52 | 8 | GREEN | GREEN |
| 5m17 | single | 1 | 1 (1) | AGREES | I 4 | I 4 | 0.897 | 1.00 / 0.14 A | 0.340 | 0.44 | 42 | GREEN | GREEN |
| 5uth | single | 1 | 1 (1) | AGREES | P 31 2 1 | P 31 2 1 | 0.555 | 1.00 / 0.69 A | 0.490 | 0.51 | 5 | GREEN | GREEN |
| 5vml | single | 1 | 1 (1) | AGREES | P 42 21 2 | P 42 21 2 | 0.782 | 1.00 / 0.22 A | 0.376 | 0.62 | 7 | GREEN | GREEN |
| 6cee | single | 1 | 1 (1) | AGREES | P 21 21 21 | P 21 21 21 | 0.689 | 1.00 / 0.29 A | 0.471 | 0.70 | 7 | GREEN | GREEN |
| 6fid | single | 1 | 1 (1) | AGREES | P 21 21 21 | P 21 21 21 | 0.868 | 1.00 / 0.16 A | 0.324 | 1.28 | 15 | GREEN | GREEN |
| 6jgh | single | 1 | 1 (1) | AGREES | P 21 21 21 | P 21 21 21 | 0.802 | 1.00 / 0.22 A | 0.439 | 0.51 | 22 | GREEN | GREEN |
| 6jgi | single | 1 | 1 (1) | AGREES | P 21 21 21 | P 21 21 21 | 0.795 | 1.00 / 0.24 A | 0.458 | 0.60 | 25 | GREEN | GREEN |
| 6jgj | single | 1 | 1 (1) | AGREES | P 21 21 21 | P 21 21 21 | 0.791 | 1.00 / 0.26 A | 0.485 | 0.53 | 26 | GREEN | GREEN |
| 6nen | single | 1 | 1 (1) | AGREES | P 3 1 2 | P 3 1 2 | 0.787 | 1.00 / 0.26 A | 0.383 | 0.86 | 13 | GREEN | GREEN |
| 6o2h | single | 1 | 1 (1) | AGREES | P 1 | P 1 | 0.663 | 1.00 / 0.36 A | 0.398 | 0.43 | 6 | GREEN | NOT_PLACED |
| 6ttn | single | 1 | 1 (1) | AGREES | P 21 21 21 | P 21 21 21 | 0.725 | 0.99 / 0.20 A | 0.413 | 0.76 | 26 | GREEN | GREEN |
| 7l6j | single | 1 | 1 (1) | AGREES | I 41 3 2 | I 41 3 2 | 0.731 | 0.99 / 0.31 A | 0.405 | 0.92 | 26 | GREEN | GREEN |
| 7l84 | single | 1 | 1 (1) | ENANTIOMORPH | P 43 21 2 | P 43 21 2 | 0.806 | 1.00 / 0.23 A | 0.381 | 0.42 | 10 | GREEN | GREEN |
| 7ris | single | 1 | 1 (1) | ENANTIOMORPH | P 32 2 1 | P 32 2 1 | 0.675 | 1.00 / 0.31 A | 0.429 | 0.43 | 16 | GREEN | GREEN |
| 7rji | single | 1 | 1 (1) | AGREES | R 3 2:H | R 3 2 | 0.564 | 0.97 / 0.48 A | 0.463 | 0.33 | 13 | GREEN | GREEN |
| 8agq | single | 1 | 1 (1) | AGREES | C 1 2 1 | C 1 2 1 | 0.802 | 1.00 / 0.27 A | 0.433 | 0.32 | 11 | GREEN | GREEN |
| 8dqb | single | 1 | 1 (1) | AGREES | I 2 3 | I 2 3 | 0.579 | 1.00 / 0.73 A | 0.462 | 1.06 | 9 | GREEN | GREEN |
| 8dyz | single | 1 | 1 (1) | ENANTIOMORPH | P 43 21 2 | P 43 21 2 | 0.793 | 1.00 / 0.27 A | 0.400 | 0.50 | 7 | GREEN | GREEN |
| 8dz7 | single | 1 | 1 (1) | AGREES | P 21 21 21 | P 21 21 21 | 0.817 | 1.00 / 0.30 A | 0.414 | 0.52 | 6 | GREEN | GREEN |
| 8k1g | single | 1 | 1 (1) | AGREES | I 4 2 2 | I 4 2 2 | 0.815 | 1.00 / 0.28 A | 0.369 | 0.75 | 18 | GREEN | GREEN |
| 8sqq | single | 1 | 1 (1) | AGREES | F 4 3 2 | F 4 3 2 | 0.744 | 1.00 / 0.27 A | 0.381 | 0.74 | 38 | GREEN | GREEN |
| 8sqt | single | 1 | 1 (1) | AGREES | F 4 3 2 | F 4 3 2 | 0.753 | 1.00 / 0.27 A | 0.381 | 0.73 | 21 | GREEN | GREEN |
| 8v2t | single | 1 | 1 (1) | AGREES | P 42 21 2 | P 42 21 2 | 0.799 | 1.00 / 0.15 A | 0.390 | 1.19 | 14 | GREEN | GREEN |
| 8v4j | single | 1 | 1 (1) | AGREES | P 42 21 2 | P 42 21 2 | 0.793 | 0.99 / 0.14 A | 0.393 | 0.49 | 17 | GREEN | GREEN |
| 9bn8 | single | 1 | 1 (1) | AGREES | P 41 | P 41 | 0.356 | 0.79 / 1.45 A | 0.495 | 0.50 | 14 | GREEN | GREEN |
| 9fcf | single | 1 | 1 (1) | AGREES | P 4 | P 4 | 0.651 | 1.00 / 0.36 A | 0.411 | 0.64 | 25 | GREEN | GREEN |
| 9fcg | single | 1 | 1 (1) | AGREES | P 4 | P 4 | 0.653 | 1.00 / 0.33 A | 0.421 | 0.49 | 23 | GREEN | GREEN |
| 9jq9 | single | 1 | 1 (1) | AGREES | P 21 21 21 | P 21 21 21 | 0.582 | 0.98 / 0.53 A | 0.486 | 0.55 | 5 | GREEN | GREEN |
| 9lxl | single | 1 | 1 (1) | AGREES | P 41 21 2 | P 41 21 2 | 0.656 | 0.99 / 0.54 A | 0.462 | 0.69 | 18 | GREEN | GREEN |
| 9mh4 | single | 1 | 1 (1) | AGREES | P 21 3 | P 21 3 | 0.400 | 0.95 / 0.99 A | 0.482 | 0.72 | 13 | GREEN | GREEN |
| 9qvv | single | 1 | 1 (1) | AGREES | I 2 2 2 | I 2 2 2 | 0.510 | 1.00 / 0.63 A | 0.443 | 1.02 | 16 | GREEN | GREEN |
| 9upt | single | 1 | 1 (1) | AGREES | P 6 | P 6 | 0.826 | 1.00 / 0.29 A | 0.359 | 1.15 | 17 | GREEN | GREEN |
| 5jvn | single | 1 | 1 (1) | AGREES | P 6 2 2 | P 6 2 2 | 0.285 (null 0.070) | 0.99 / 0.59 A | 0.504 | 2.93 | 23 | PLACED_WEAK | GREEN |
| 6ukf | single | 1 | 1 (1) | AGREES | P 1 21 1 | P 1 21 1 | 0.249 (null 0.031) | 0.83 / 1.32 A | 0.524 | 0.40 | 24 | PLACED_WEAK | GREEN |
| 8xtf | single | 1 | 1 (1) | AGREES | R 3 2:H | R 3 2 | 0.183 (null 0.028) | 0.57 / 2.72 A | 0.518 | 0.64 | 26 | PLACED_WEAK | GREEN |
| 8u0i | single | 1 | 1 (1) | ENANTIOMORPH | P 43 21 2 | P 43 21 2 | 0.495 | 0.96 / 0.47 A | 0.504 | 0.50 | 10 | PLACED_RFREE | GREEN |
| 9ig7 | single | 1 | 1 (1) | AGREES | P 21 21 2 | P 21 21 2 | 0.322 | 0.96 / 1.03 A | 0.506 | 1.49 | 41 | PLACED_RFREE | GREEN |
| 3ky7 | single | 1 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 43 3 2 | - | - | - | 0.59 | 16 | NOT_PLACED | NOT_PLACED |
| 5t39 | single | 1 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 1 21 1 | - | - | - | 0.14 | 16 | NOT_PLACED | NOT_PLACED |
| 6rym | single | 1 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 43 | - | - | - | 0.27 | 8 | NOT_PLACED | NOT_PLACED |
| 8qq7 | single | 1 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 64 2 2 | - | - | - | 0.66 | 7 | NOT_PLACED | NOT_PLACED |
| 9chw | single | 1 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 61 | - | - | - | 0.86 | 16 | NOT_PLACED | NOT_PLACED |
| 9yzk | single | 1 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | C 1 2 1 | - | - | - | 0.40 | 7 | NOT_PLACED | NOT_PLACED |
| 8sqo | single | 1 | - | exit 1: Processing failed: Trying to reverse singular matrix. Column 0... | - | P 4 3 2 | - | - | - | - | 17 | FAILED | GREEN |
| 9zmu | single | 1 | - | exit 1: Processing failed: Trying to reverse singular matrix. Column 0... | - | P 65 2 2 | - | - | - | - | 21 | FAILED | GREEN |
| 2wnn | multi | 4 | 4 (4) | AGREES | P 1 21 1 | P 1 21 1 | 0.869 | 1.00 / 0.27 A | 0.362 | 1.06 | 26 | GREEN | GREEN |
| 2wnq | multi | 4 | 4 (4) | TWIN_SUBGROUP | P 1 21 1 | P 1 21 1 | 0.835 (mr model) | 1.00 / 0.33 A | 0.392 | 1.82 | 22 | GREEN | RED_WRONG |
| 2wnz | multi | 4 | 4 (4) | AGREES | P 1 21 1 | P 1 21 1 | 0.904 | 1.00 / 0.14 A | 0.326 | 1.14 | 17 | GREEN | GREEN |
| 2xfw | multi | 4 | 4 (4) | AGREES | P 1 21 1 | P 1 21 1 | 0.900 | 1.00 / 0.15 A | 0.325 | 1.13 | 38 | GREEN | GREEN |
| 3meb | multi | 2 | 2 (2) | AGREES | P 1 21 1 | P 1 21 1 | 0.678 | 0.99 / 0.72 A | 0.459 | 0.87 | 6 | GREEN | GREEN |
| 4bwl | multi | 4 | 4 (4) | TWIN_SUBGROUP | P 1 21 1 | P 1 21 1 | 0.841 (mr model) | 1.00 / 0.27 A | 0.374 | 1.86 | 20 | GREEN | GREEN |
| 4mtk | multi | 6 | 6 (6) | AGREES | P 61 | P 61 | 0.443 | 0.98 / 0.94 A | 0.446 | 9.14 | 26 | GREEN | GREEN |
| 4p8r | multi | 4 | 4 (4) | ENANTIOMORPH | P 65 2 2 | P 65 2 2 | 0.827 | 1.00 / 0.28 A | 0.379 | 3.28 | 27 | GREEN | GREEN |
| 5cc8 | multi | 2 | 2 (2) | SPACE_GROUP | P 2 21 21 | P 21 21 2 | 0.762 (mr model) | 1.00 / 1.04 A | 0.428 | 1.59 | 9 | GREEN | not in survey |
| 5j23 | multi | 4 | 4 (4) | AGREES | R 3:H | R 3 | 0.823 | 1.00 / 0.64 A | 0.347 | 1.42 | 18 | GREEN | GREEN |
| 5ky6 | multi | 4 | 4 (4) | SPACE_GROUP | P 1 21 1 | P 1 21 1 | 0.805 (mr model) | 1.00 / 0.20 A | 0.380 | 1.46 | 15 | GREEN | GREEN |
| 5lzl | multi | 12 | 10 (10) | AGREES | P 31 2 1 | P 31 2 1 | 0.632 | 0.99 / 0.44 A | 0.378 | 5.25 | 13 | GREEN | GREEN |
| 5mln | multi | 2 | 2 (2) | AGREES | P 21 21 2 | P 21 21 2 | 0.820 | 1.00 / 0.19 A | 0.354 | 1.16 | 12 | GREEN | GREEN |
| 5ojv | multi | 2 | 2 (2) | AGREES | P 21 21 2 | P 21 21 2 | 0.881 | 1.00 / 0.17 A | 0.311 | 1.63 | 25 | GREEN | GREEN |
| 6f3p | multi | 2 | 2 (2) | AGREES | C 1 2 1 | C 1 2 1 | 0.644 | 1.00 / 0.48 A | 0.468 | 0.83 | 25 | GREEN | GREEN |
| 6fvz | multi | 2 | 2 (2) | AGREES | C 2 2 2 | C 2 2 2 | 0.685 | 1.00 / 0.46 A | 0.444 | 2.86 | 24 | GREEN | GREEN |
| 6fwc | multi | 2 | 2 (2) | AGREES | C 2 2 2 | C 2 2 2 | 0.669 | 1.00 / 0.49 A | 0.449 | 2.84 | 16 | GREEN | GREEN |
| 6g1f | multi | 6 | 5 (5) | AGREES | C 1 2 1 | C 1 2 1 | 0.759 | 1.00 / 0.24 A | 0.355 | 2.06 | 20 | GREEN | GREEN |
| 6i3j | multi | 2 | 2 (2) | AGREES | F 2 2 2 | F 2 2 2 | 0.852 | 1.00 / 0.17 A | 0.341 | 1.27 | 16 | GREEN | GREEN |
| 6p8j | multi | 4 | 4 (4) | AGREES | P 1 21 1 | P 1 21 1 | 0.806 | 1.00 / 0.32 A | 0.392 | 1.16 | 37 | GREEN | GREEN |
| 6p8p | multi | 4 | 4 (4) | AGREES | P 4 | P 4 | 0.849 | 1.00 / 0.26 A | 0.382 | 0.86 | 12 | GREEN | GREEN |
| 6u7g | multi | 4 | 2 (2) | AGREES | P 1 21 1 | P 1 21 1 | 0.396 | 1.00 / 0.64 A | 0.479 | 1.72 | 14 | GREEN | GREEN |
| 6ze4 | multi | 2 | 2 (2) | AGREES | P 21 21 21 | P 21 21 21 | 0.741 | 1.00 / 0.62 A | 0.471 | 2.13 | 29 | GREEN | GREEN |
| 6zqr | multi | 2 | 2 (2) | AGREES | P 4 | P 4 | 0.855 | 1.00 / 0.17 A | 0.308 | 1.59 | 13 | GREEN | GREEN |
| 6zqy | multi | 2 | 2 (2) | AGREES | P 4 | P 4 | 0.862 | 1.00 / 0.17 A | 0.323 | 1.46 | 25 | GREEN | GREEN |
| 6zr0 | multi | 2 | 2 (2) | AGREES | P 4 | P 4 | 0.862 | 1.00 / 0.17 A | 0.325 | 1.59 | 15 | GREEN | GREEN |
| 7dkp | multi | 4 | 4 (4) | AGREES | P 1 21 1 | P 1 21 1 | 0.814 | 1.00 / 0.27 A | 0.388 | 0.95 | 18 | GREEN | GREEN |
| 7kcn | multi | 2 | 2 (2) | AGREES | P 41 2 2 | P 41 2 2 | 0.777 | 1.00 / 0.25 A | 0.390 | 0.72 | 15 | GREEN | GREEN |
| 7os3 | multi | 2 | 2 (2) | AGREES | P 21 21 21 | P 21 21 21 | 0.777 | 1.00 / 1.21 A | 0.416 | 2.16 | 18 | GREEN | GREEN |
| 7ou1 | multi | 4 | 3 (3) | AGREES | P 1 21 1 | P 1 21 1 | 0.697 | 1.00 / 0.50 A | 0.456 | 1.90 | 14 | GREEN | GREEN |
| 7pq7 | multi | 2 | 2 (2) | AGREES | C 1 2 1 | C 1 2 1 | 0.656 | 1.00 / 0.43 A | 0.445 | 0.52 | 7 | GREEN | GREEN |
| 7yzx | multi | 2 | 1 (1) | AGREES | P 63 2 2 | P 63 2 2 | 0.776 | 1.00 / 0.33 A | 0.392 | 1.53 | 24 | GREEN | GREEN |
| 8oic | multi | 8 | 8 (8) | AGREES | P 1 | P 1 | 0.706 | 1.00 / 0.33 A | 0.378 | 2.48 | 23 | GREEN | GREEN |
| 8owm | multi | 6 | 6 (6) | AGREES | P 1 | P 1 | 0.553 | 1.00 / 0.79 A | 0.465 | 2.16 | 31 | GREEN | GREEN |
| 8qaw | multi | 8 | 7 (7) | AGREES | R 3:H | R 3 | 0.668 | 1.00 / 0.24 A | 0.412 | 2.00 | 80 | GREEN | GREEN |
| 8qj5 | multi | 2 | 2 (2) | AGREES | P 1 21 1 | P 1 21 1 | 0.743 | 1.00 / 0.39 A | 0.420 | 0.69 | 11 | GREEN | GREEN |
| 8r5r | multi | 4 | 4 (4) | AGREES | P 21 21 21 | P 21 21 21 | 0.562 | 0.98 / 0.51 A | 0.444 | 1.89 | 16 | GREEN | GREEN |
| 8rud | multi | 4 | 4 (4) | AGREES | P 1 21 1 | P 1 21 1 | 0.795 | 1.00 / 0.57 A | 0.411 | 1.61 | 30 | GREEN | GREEN |
| 8s38 | multi | 3 | 3 (3) | SPACE_GROUP | I 21 21 21 | I 21 21 21 | 0.372 (mr model) | 1.00 / 0.84 A | 0.498 | 4.49 | 32 | GREEN | GREEN |
| 8sa8 | multi | 4 | 4 (4) | AGREES | C 1 2 1 | C 1 2 1 | 0.867 | 1.00 / 0.95 A | 0.376 | 1.42 | 38 | GREEN | GREEN |
| 8xbp | multi | 2 | 2 (2) | AGREES | C 1 2 1 | C 1 2 1 | 0.542 | 0.99 / 0.61 A | 0.474 | 0.54 | 18 | GREEN | GREEN |
| 8ys9 | multi | 2 | 2 (2) | AGREES | P 21 21 21 | P 21 21 21 | 0.408 | 1.00 / 0.47 A | 0.492 | 1.19 | 20 | GREEN | GREEN |
| 9b22 | multi | 2 | 2 (2) | AGREES | P 1 21 1 | P 1 21 1 | 0.650 | 0.99 / 0.38 A | 0.445 | 0.55 | 11 | GREEN | GREEN |
| 9c18 | multi | 2 | 2 (2) | AGREES | P 1 | P 1 | 0.764 | 1.00 / 0.28 A | 0.363 | 0.45 | 6 | GREEN | GREEN |
| 9gdj | multi | 3 | 3 (3) | AGREES | P 41 21 2 | P 41 21 2 | 0.669 | 1.00 / 0.34 A | 0.426 | 2.08 | 82 | GREEN | GREEN |
| 9gjx | multi | 6 | 6 (6) | AGREES | P 1 21 1 | P 1 21 1 | 0.670 | 1.00 / 0.37 A | 0.384 | 1.57 | 18 | GREEN | GREEN |
| 9h0q | multi | 10 | 8 (8) | AGREES | R 3 2:H | R 3 2 | 0.672 | 1.00 / 0.22 A | 0.405 | 4.93 | 31 | GREEN | GREEN |
| 9i80 | multi | 8 | 3 (3) | AGREES | P 41 | P 41 | 0.338 | 1.00 / 0.46 A | 0.494 | 1.93 | 36 | GREEN | GREEN |
| 9p7q | multi | 2 | 1 (1) | AGREES | C 1 2 1 | C 1 2 1 | 0.791 | 0.99 / 0.38 A | 0.411 | 0.52 | 8 | GREEN | GREEN |
| 9pbb | multi | 2 | 1 (1) | AGREES | C 1 2 1 | C 1 2 1 | 0.805 | 0.99 / 0.40 A | 0.388 | 0.36 | 9 | GREEN | GREEN |
| 9q41 | multi | 2 | 2 (2) | AGREES | C 2 2 21 | C 2 2 21 | 0.681 | 1.00 / 0.35 A | 0.414 | 0.73 | 19 | GREEN | GREEN |
| 9q66 | multi | 3 | 3 (3) | AGREES | P 1 21 1 | P 1 21 1 | 0.806 | 1.00 / 0.32 A | 0.344 | 1.47 | 18 | GREEN | GREEN |
| 9qw2 | multi | 3 | 3 (3) | AGREES | P 1 21 1 | P 1 21 1 | 0.775 | 1.00 / 0.23 A | 0.371 | 0.73 | 16 | GREEN | GREEN |
| 9s02 | multi | 5 | 5 (5) | AGREES | P 21 21 2 | P 21 21 2 | 0.780 | 0.99 / 0.22 A | 0.371 | 2.85 | 25 | GREEN | GREEN |
| 9v16 | multi | 4 | 4 (4) | AGREES | P 41 21 2 | P 41 21 2 | 0.597 | 0.99 / 0.63 A | 0.403 | 8.62 | 45 | GREEN | GREEN |
| 9w3y | multi | 4 | 4 (4) | AGREES | P 21 21 21 | P 21 21 21 | 0.727 | 0.99 / 0.54 A | 0.488 | 1.62 | 10 | GREEN | UNDECIDED |
| 9zlo | multi | 2 | 2 (2) | AGREES | P 21 21 21 | P 21 21 21 | 0.611 | 0.99 / 0.62 A | 0.468 | 0.81 | 15 | GREEN | GREEN |
| 7q6j | multi | 2 | 1 (1) | AGREES | P 21 21 21 | P 21 21 21 | 0.193 (null 0.074) | 0.80 / 2.16 A | 0.531 | 1.44 | 17 | PLACED_WEAK | UNDECIDED |
| 6hwj | multi | 2 | 2 (2) | AGREES | P 1 21 1 | P 1 21 1 | 0.313 | 0.83 / 1.51 A | 0.501 | 0.75 | 9 | PLACED_RFREE | GREEN |
| 6pxb | multi | 6 | - | UNDECIDED: the PAE domains placed disagree | - | P 32 | - | - | - | 2.16 | 11 | UNDECIDED | UNDECIDED |
| 9i0a | multi | 4 | - | UNDECIDED: P 21 2 21's placement and its move by half the tNCS vector ... | - | P 21 21 2 | - | - | - | 2.78 | 43 | UNDECIDED | GREEN |
| 9t6s | multi | 4 | - | UNDECIDED: P 21 2 21's placement and its move by half the tNCS vector ... | - | P 21 21 21 | - | - | - | 1.18 | 17 | UNDECIDED | UNDECIDED |
| 9yl4 | multi | 12 | - | UNDECIDED: P 21 21 21 and P 2 21 21 within 0.03 in R-free | - | P 21 21 21 | - | - | - | 2.09 | 16 | UNDECIDED | UNDECIDED |
| 3mc4 | multi | 2 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | R 3 | - | - | - | 0.09 | 4 | NOT_PLACED | NOT_PLACED |
| 6cs9 | multi | 2 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 1 21 1 | - | - | - | 0.15 | 7 | NOT_PLACED | NOT_PLACED |
| 6hv2 | multi | 2 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 61 2 2 | - | - | - | 0.14 | 17 | NOT_PLACED | NOT_PLACED |
| 6iu5 | multi | 8 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 31 | - | - | - | 0.80 | 11 | NOT_PLACED | NOT_PLACED |
| 6iu6 | multi | 8 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 31 | - | - | - | 0.71 | 11 | NOT_PLACED | NOT_PLACED |
| 6iu8 | multi | 8 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 31 | - | - | - | 0.76 | 8 | NOT_PLACED | NOT_PLACED |
| 6iu9 | multi | 8 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 31 | - | - | - | 0.75 | 11 | NOT_PLACED | NOT_PLACED |
| 6oww | multi | 8 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 1 21 1 | - | - | - | 0.63 | 18 | NOT_PLACED | NOT_PLACED |
| 6r72 | multi | 4 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 1 21 1 | - | - | - | 1.48 | 17 | NOT_PLACED | NOT_PLACED |
| 6rlr | multi | 4 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 1 | - | - | - | 0.21 | 10 | NOT_PLACED | NOT_PLACED |
| 6v2r | multi | 2 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 41 21 2 | - | - | - | 0.19 | 6 | NOT_PLACED | NOT_PLACED |
| 6wzo | multi | 4 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 1 | - | - | - | 0.24 | 25 | NOT_PLACED | not in survey |
| 7d98 | multi | 4 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 61 2 2 | - | - | - | 4.86 | 11 | NOT_PLACED | NOT_PLACED |
| 7raa | multi | 4 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 43 21 2 | - | - | - | 1.04 | 14 | NOT_PLACED | NOT_PLACED |
| 8egn | multi | 2 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 21 21 21 | - | - | - | 0.70 | 8 | NOT_PLACED | NOT_PLACED |
| 8xte | multi | 6 | - | NOT_PLACED: no group of either merge holds a placed model | - | P 32 | - | - | - | 1.43 | 20 | NOT_PLACED | NOT_PLACED |
| 8xtg | multi | 6 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 32 | - | - | - | 0.99 | 18 | NOT_PLACED | NOT_PLACED |
| 9crw | multi | 8 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 1 21 1 | - | - | - | 1.73 | 12 | NOT_PLACED | NOT_PLACED |
| 9fhc | multi | 2 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | I 2 3 | - | - | - | 4.08 | 28 | NOT_PLACED | NOT_PLACED |
| 9gqg | multi | 2 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 32 2 1 | - | - | - | 0.16 | 12 | NOT_PLACED | NOT_PLACED |
| 9hnc | multi | 16 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 1 2 1 | - | - | - | 1.02 | 23 | NOT_PLACED | NOT_PLACED |
| 9ih9 | multi | 6 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | C 1 2 1 | - | - | - | 1.30 | 13 | NOT_PLACED | NOT_PLACED |
| 9rci | multi | 2 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 1 | - | - | - | 0.23 | 10 | NOT_PLACED | NOT_PLACED |
| 9vyb | multi | 2 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 21 21 21 | - | - | - | 0.83 | 28 | NOT_PLACED | NOT_PLACED |
| 9z72 | multi | 5 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 31 2 1 | - | - | - | 0.90 | 21 | NOT_PLACED | NOT_PLACED |
| 8v4o | multi | 3 | - | exit 1: Processing failed: Trying to reverse singular matrix. Column 0... | - | P 61 2 2 | - | - | - | - | 30 | FAILED | GREEN |
| 6pxc | partial | 2 | 1 (1) | AGREES | I 2 2 2 | I 2 2 2 | 0.498 | 1.00 / 0.47 A | 0.477 | 0.73 | 8 | GREEN | GREEN |
| 7ph1 | partial | 2 | 1 (1) | AGREES | I 2 2 2 | I 2 2 2 | 0.641 | 0.93 / 0.28 A | 0.457 | 0.50 | 37 | GREEN | GREEN |
| 7qis | partial | 8 | 2 (2) | AGREES | P 61 | P 61 | 0.603 | 1.00 / 0.26 A | 0.438 | 1.52 | 18 | GREEN | GREEN |
| 8iya | partial | 6 | 3 (3) | AGREES | C 1 2 1 | C 1 2 1 | 0.680 | 0.99 / 0.32 A | 0.361 | 0.70 | 8 | GREEN | GREEN |
| 9khr | partial | 1 | 1 (1) | AGREES | P 21 21 21 | P 21 21 21 | 0.560 | 0.97 / 0.52 A | 0.485 | 0.70 | 9 | GREEN | GREEN |
| 9o0h | partial | 1 | 3 (1) | AGREES | P 21 21 21 | P 21 21 21 | 0.503 | 1.00 / 0.26 A | 0.431 | 2.81 | 30 | GREEN (2 spurious copies) | GREEN |
| 9e2t | partial | 10 | 2 (2) | AGREES | P 1 | P 1 | 0.182 (null 0.026) | 1.00 / 0.54 A | 0.491 | 1.70 | 32 | PLACED_WEAK | GREEN |
| 9sl0 | partial | 3 | 1 (1) | AGREES | P 21 21 21 | P 21 21 21 | 0.398 | 0.99 / 0.55 A | 0.510 | 1.17 | 32 | PLACED_RFREE | GREEN |
| 6z8o | partial | 4 | - | UNDECIDED: P 1 21 1's placement and its move by half the tNCS vector f... | - | P 1 21 1 | - | - | - | 0.78 | 12 | UNDECIDED | UNDECIDED |
| 6z9g | partial | 8 | - | UNDECIDED: P 1 21 1's placement and its move by half the tNCS vector f... | - | P 1 21 1 | - | - | - | 1.13 | 35 | UNDECIDED | GREEN |
| 8tha | partial | 1 | - | UNDECIDED: a PAE domain alone chooses P 64 | - | P 64 | - | - | - | 0.08 | 9 | UNDECIDED | UNDECIDED |
| 9min | partial | 10 | - | UNDECIDED: P 21 21 2's placement and its move by half the tNCS vector ... | - | P 21 21 21 | - | - | - | 2.09 | 49 | UNDECIDED | UNDECIDED |
| 6moj | partial | 2 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | I 41 2 2 | - | - | - | 1.54 | 29 | NOT_PLACED | NOT_PLACED |
| 6oel | partial | 5 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | F 41 3 2 | - | - | - | 5.00 | 22 | NOT_PLACED | NOT_PLACED |
| 6qaj | partial | 2 | - | NOT_PLACED: no group of either merge holds a placed model | - | C 2 2 21 | - | - | - | 3.53 | 15 | NOT_PLACED | NOT_PLACED |
| 6yqf | partial | 4 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 21 21 2 | - | - | - | 1.05 | 34 | NOT_PLACED | NOT_PLACED |
| 7mzt | partial | 3 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 21 21 2 | - | - | - | 4.48 | 24 | NOT_PLACED | NOT_PLACED |
| 7n0i | partial | 12 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 21 21 21 | - | - | - | 0.93 | 16 | NOT_PLACED | not in survey |
| 7n2s | partial | 5 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 1 21 1 | - | - | - | 0.32 | 7 | NOT_PLACED | NOT_PLACED |
| 7qij | partial | 54 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 21 21 21 | - | - | - | 10.78 | 51 | NOT_PLACED | NOT_PLACED |
| 8t7r | partial | 50 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | C 1 2 1 | - | - | - | 2.33 | 28 | NOT_PLACED | NOT_PLACED |
| 8tyy | partial | 2 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | F 4 3 2 | - | - | - | 2.08 | 57 | NOT_PLACED | NOT_PLACED |
| 8y74 | partial | 6 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | C 1 2 1 | - | - | - | 0.65 | 8 | NOT_PLACED | NOT_PLACED |
| 9qw8 | partial | 4 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 1 | - | - | - | 0.91 | 28 | NOT_PLACED | NOT_PLACED |
| 9rcs | partial | 2 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | P 1 21 1 | - | - | - | 0.42 | 10 | NOT_PLACED | NOT_PLACED |
| 9rp9 | partial | 3 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | C 1 2 1 | - | - | - | 0.17 | 12 | NOT_PLACED | NOT_PLACED |
| 9z44 | partial | 2 | - | NOT_PLACED: no group of the answer's merge holds a placed model | - | C 1 2 1 | - | - | - | 0.08 | 9 | NOT_PLACED | NOT_PLACED |

## Scratch material (`/data/tmp/afscan-3be5dc/`)
`afscan.py` (set list + battery `run_sets` driver), `post.py` (classification), `rscheck.py` (real-space check), `nullcc.py` (turned-model null), `ceiling.py` (superposition ceiling; not used for verdicts, unreliable where a domain has moved), `copies.py`, `classified.json`, `copies.json`, `full.out`, `rerun_9zmu/` (GPU crash repro + `--no-gpu` run).
