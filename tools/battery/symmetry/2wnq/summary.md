# 2wnq: space-group evidence

**The deposited P 21 with a near-perfect twin is supported; the deposited model gives C 2 2 21 no support.**

| | |
|:--|:--|
| Deposition | P 1 21 1, 4 polymer chains, d_min 1.80 A, R-free 0.25312; twin laws -H,-K,H+L 0.463 |
| rugnux (battery run 20261012-0139, rc175 fcbe920) | C 2 2 21, d_min 1.649 A |
| Battery row | fail (sym_over) |

## ZANUDA with the deposited model

R-free after refinement in each group ZANUDA tested, as step 2 / step 3 of its log (step 2: the
model refined in each subgroup of the pseudo-symmetric group; step 3: the best of those
re-symmetrised towards the higher groups). "-" not refined in that step; groups are numbered as in
the log, so two columns with one name are different subgroups of one type.

| data, free set | starting R / R-free | P 1 (#1) | P 1 21 1 (#2) | ZANUDA prefers | keeps deposited group |
|:--|--:|--:|--:|:--|:--|
| rugnux, free set 0 | 0.3413 / 0.3362 | 0.3432 / 0.3432 | 0.3427 / 0.3464 | P 1 21 1 | yes |
| rugnux, free set 1 | 0.3409 / 0.3435 | 0.3508 / 0.3509 | 0.3511 / 0.3532 | P 1 21 1 | yes |
| rugnux, free set 2 | 0.3415 / 0.3324 | 0.3397 / 0.3400 | 0.3420 / 0.3443 | P 1 21 1 | yes |
| depositor's, their free set | 0.2492 / 0.2782 | 0.2812 / 0.2810 | 0.2823 / 0.2820 | P 1 21 1 | yes |

## POINTLESS

| data | Laue groups (likelihood) | best space group | Laue / absences / total probability |
|:--|:--|:--|:--|
| POINTLESS on rugnux unmerged | C m m m 0.936, P 1 2/m 1 0.027, C 1 2/m 1 0.018 | C 2 2 21 | 0.936 / 0.976 / 0.913 |
| POINTLESS on depositor's merged | P 1 2/m 1 0.992, C m m m 0.008 | P 1 21 1 | 0.992 / 0.997 / 0.989 |

## Reading

This is the same situation as 4bwl. ZANUDA's pseudo-symmetric group is P 21: no C 2 2 21 operator
maps the four chains onto the crystal within 3 A, so -h,-k,h+l (deposited fraction 0.46) is a
twin law. ZANUDA keeps P 21 on all four data sets, with R-free 0.344-0.353 on ours and 0.282 on
the depositor's. POINTLESS on our unmerged observations reads Cmmm (0.94). The depositor's
amplitudes read 2/m (0.99) despite the declared twin, so they are detwinned and say nothing
about the twin operator.

**Conclusion:** The intensities alone cannot decide this set; the deposited model favours P 21 and a twin. The
failure stands; no alternative is proposed.

These are what the programs found. An exact pseudo-symmetry, a twin or another special effect can
produce any of them, so they bear on which answers the battery accepts, not on whether the
deposition is right.

Programs: CCP4 9.0.014 - POINTLESS 1.14.2, AIMLESS 0.8.2, CTRUNCATE, ZANUDA 1.097 (REFMAC
5.8.0431). Made by `tools/battery/symmetry_evidence.py`; rugnux's observations are the battery
run's own, re-run with the unmerged export (p.hkl identical to the run's).
