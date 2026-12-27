# 8s38: space-group evidence

**The intensities cannot separate I 2 2 2 from I 21 21 21, as the battery already scores it; the deposited model (I 21 21 21) is consistent.**

| | |
|:--|:--|
| Deposition | I 21 21 21, 3 polymer chains, d_min 1.89 A, R-free 0.1873; twin laws none declared |
| rugnux (battery run 20261012-0139, rc175 fcbe920) | I 2 2 2, d_min 1.638 A |
| Battery row | pass |

## ZANUDA with the deposited model

R-free after refinement in each group ZANUDA tested, as step 2 / step 3 of its log (step 2: the
model refined in each subgroup of the pseudo-symmetric group; step 3: the best of those
re-symmetrised towards the higher groups). "-" not refined in that step; groups are numbered as in
the log, so two columns with one name are different subgroups of one type.

| data, free set | starting R / R-free | P 1 (#1) | C 1 2 1 (#2) | C 1 2 1 (#3) | C 1 2 1 (#4) | I 21 21 21 (#5) | ZANUDA prefers | keeps deposited group |
|:--|--:|--:|--:|--:|--:|--:|:--|:--|
| rugnux, free set 0 | 0.2505 / 0.2554 | 0.2631 / 0.2631 | 0.2633 / 0.2640 | 0.2630 / - | 0.2632 / - | 0.2656 / 0.2665 | I 21 21 21 | yes |
| rugnux, free set 1 | 0.2506 / 0.2527 | 0.2579 / 0.2579 | 0.2578 / 0.2582 | 0.2593 / - | 0.2589 / - | 0.2617 / 0.2624 | I 21 21 21 | yes |
| rugnux, free set 2 | 0.2507 / 0.2513 | 0.2593 / 0.2593 | 0.2598 / 0.2603 | 0.2596 / - | 0.2588 / - | 0.2615 / 0.2625 | I 21 21 21 | yes |
| depositor's, their free set | 0.2359 / 0.2521 | 0.2511 / 0.2515 | 0.2534 / 0.2542 | 0.2537 / - | 0.2530 / - | 0.2551 / 0.2570 | I 21 21 21 | yes |

## POINTLESS

| data | Laue groups (likelihood) | best space group | Laue / absences / total probability |
|:--|:--|:--|:--|
| POINTLESS on rugnux unmerged | I m m m 0.981, I 1 2/m 1 0.006, I 1 2/m 1 0.006 | I 2 2 2 | 0.981 / 1.000 / 0.981 |
| POINTLESS on depositor's merged | I m m m 1.000 | I 21 21 21 | 1.000 / 1.000 / 1.000 |

## Reading

I 2 2 2 and I 21 21 21 have the same reflection conditions: the body centring already removes every
odd-order axial reflection, and none is measured in either data set. POINTLESS gives the two equal
probability on our observations (Laue class mmm, 0.98) and on the depositor's amplitudes (1.00).
ZANUDA keeps I 21 21 21 on all four data sets (R-free 0.26-0.27 on ours, 0.26 on the
depositor's). Its pseudo-symmetric group is I 21 21 21 itself, so I 2 2 2, which would be a
different structure, is not tested. The choice rests on the deposited model, refined in
I 21 21 21 to R-free 0.187.

**Conclusion:** No manifest change. The row passes as indistinguishable from the intensities, and the deposited
model decides the group.

These are what the programs found. An exact pseudo-symmetry, a twin or another special effect can
produce any of them, so they bear on which answers the battery accepts, not on whether the
deposition is right.

Programs: CCP4 9.0.014 - POINTLESS 1.14.2, AIMLESS 0.8.2, CTRUNCATE, ZANUDA 1.097 (REFMAC
5.8.0431). Made by `tools/battery/symmetry_evidence.py`; rugnux's observations are the battery
run's own, re-run with the unmerged export (p.hkl identical to the run's).
