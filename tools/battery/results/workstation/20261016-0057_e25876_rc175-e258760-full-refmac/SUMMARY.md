# Full battery with the REFMAC check: rc175 3be5dcaac (2026-10-16)

- **Run:** `/data/battery/runs/20261016-0057_e25876_rc175-e258760-full-refmac`. The binary is e25876055; the rugnux code is identical to the pushed 3be5dcaac, whose later commits are docs only. Command: `battery.py run --gpulock --model-check`, open and in-house arms, 254 sets.
- **Baseline:** `/data/battery/runs/20261013-1944_a45135_rc175-a451359-full`, the site baseline from before this round. Comparison: `battery.py compare <baseline> <this run>`.
- **Machine:** workstation, Ryzen 9 5950X with an RTX 5080 16 GB. The battery ran on its own, 00:57–09:41.

## Verdicts: unchanged

| | pass | fail | unscored |
|:--|--:|--:|--:|
| baseline (a45135) | 243 | 7 | 4 |
| this run | 243 | 7 | 4 |

No set changed its verdict. The 7 failures and 4 unscored sets are the same sets as in the baseline, for example 3r6o, 5cc8, 5ebi and 9hnc (space group vs reference) and 7k1l and 7mzt (screw axis undeterminable).

Total rugnux wall time over the 254 sets: 1.16 h, against 1.14 h for the baseline.

## Changed beyond noise: 15 sets, all from the beam-stop tilt fix

Every changed set has a tilted detector in its header, and its beam-stop mask changed:
- the open-arm Saturn sets are tilted 5–10°;
- the in-house X06DA sets are tilted −0.08/−0.22°;
- 8c3e is tilted 0.09°;
- the small molecules are tilted 20–30°.

That is the owner-approved change c207012a1, which makes the shadow finder's rings follow 2θ. No other result-changing commit of this round touches these runs:
- the float CPU fit applies only to `--no-gpu`;
- the MR FFT and tie rule apply only to MR;
- the stills default applies only to stills.

**Clear gains, on the strongly tilted sets:**

| set | beam-stop mask | d_min | completeness / note |
|:--|:--|:--|:--|
| 3mc4 | 26.5 → 5.9 % | 1.75 → 1.73 | completeness up (77 → 91 % per the fix's own run) |
| 3meb | 37 → 9 % | 1.70 → 1.62 | completeness up; R_meas 14.6 → 19.8 %, R_free (placement) .206 → .238 |
| 5vml | 39 → 6 % | 1.91 → 1.53 | R_meas 9.6 → 11.8 %, R_free .153 → .171 |
| 3r6o (fail, as before) | 41 → 10 % | 1.53 → 1.66 | completeness 43 → 98 % per the fix's own run |
| 5cc8 (fail, as before) | 33 → 7 % | 1.53 | completeness up |
| 3p85 | 14 → 6 % | 1.62 | anomalous σ 8.97 → 10.03 |
| cytidine / L-alanine | slightly larger masks | = | SHELXL R1 0.0644 → 0.0630 / 0.0318 → 0.0313 |

R_meas and the placement R_free rise on 3meb and 5vml. Those merges now include high-angle data from the far side of the detector, and they reach a different d_min, so these numbers are not like-for-like.

**Small mask changes, large swings on pathological in-house sets** (header tilt −0.08/−0.22°):

| set | mask (px) | what moved |
|:--|:--|:--|
| myob_x06da_powder_1 | 121413 → 102886 | CC½ 0.578 → 0.812, ISa 3.8 → 2.6, R_meas 74 → 89 % |
| myob_x06da_split | 94927 → 94691 | d_min 1.86 → 1.73, R_meas 78 → 116 %, R_free .402 → .438 |
| myob_x06da_powder_2 | 102675 → 102496 | CC½ 0.783 → 0.870 |
| myob_x06da_sparse | 24837 → 24784 | ISa 4.4 → 5.2, R_free .424 → .410 |
| lyso_x06da_atten_wedge | 56443 → 57052 | R_meas 41 → 50 % |
| lyso_x06da_half_image | (moving shadow, see the deferred beam-stop items) | R_meas 245 → 287 % |
| 8c3e (fail, as before) | 7109 → 7063 | anomalous σ only |

These are the battery's deliberately hard in-house variants: powder, split crystal, sparse, attenuated wedge, half image. A change of a few hundred mask pixels moves them out of all proportion, in both directions. The well-behaved sets with the same detector tilt (insu_I_x06da_ref, myob_x06da, the x10sa standards) are unchanged beyond noise.

## REFMAC check: the first full run with it

The REFMAC numbers can't be compared with the baseline, because it ran without the check. They are reported here as they stand. The method is in `docs/RUGNUX_BENCHMARKING.md`, "The REFMAC model check":
- the first cycle is a rigid-body cycle against rugnux's merged data, in the deposited setting;
- then 10 cycles of isotropic-B refinement;
- both protocols are run on the depositor's data as well, with the same free set.

- **Ran:** 201 open-arm sets.
- **Skipped:** 6 small-molecule sets that are not PDB entries: cuhf2, cytidine, dnba, lalanine, metformin, nidppe.
- **R_free ratio, rugnux data / depositor's data:**

  | | n | median | mean |
  |:--|--:|--:|--:|
  | first cycle | 200 | 1.0004 | 1.011 |
  | after 10 refinement cycles | 198 | 1.0036 | 1.025 |

- **Distribution of the refined ratio:**

  | ratio | sets |
  |:--|--:|
  | ≤ 1.00 (rugnux's data refine as well as or better than the depositor's) | 85 |
  | 1.00–1.05 | 67 |
  | 1.05–1.10 | 25 |
  | > 1.10 | 21 |

- **Best refined ratios:** 2wnn 0.81, 7arr 0.85, 7qij 0.89.
- **Worst refined ratios:**
  - 9qw8 1.48, 3mc4 1.43, 3r6o 1.42, 8qq7 1.37, 9i80 1.33, 6iu6 1.33;
  - 3mc4 and 3r6o are tilted Saturn sets whose merges now cover more of the detector.
  - The worst are worth a look as a separate topic. They were not examined here.

## Conclusion

No verdict changed. Every difference against the baseline is accounted for by the approved beam-stop tilt fix: gains on the strongly tilted sets, and noise-level mask changes that swing the pathological in-house variants. With rugnux's merged data, the deposited models refine to R-free equal to the depositor's data in the median (refined ratio 1.004), with a tail of 21 sets above 1.10.
