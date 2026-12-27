# 6pxb: space-group evidence

**ZANUDA keeps the deposited P 32 on every data set; P 32 1 2 with the deposited model refines far worse.**

| | |
|:--|:--|
| Deposition | P 32, 6 polymer chains, d_min 1.7470 A, R-free 0.2630; twin laws none declared |
| rugnux (battery run 20261012-0139, rc175 fcbe920) | P 31 1 2, d_min 1.406 A |
| Battery row | pass (accepted_alternative), accepted alternative P 32 1 2 |

## ZANUDA with the deposited model

R-free after refinement in each group ZANUDA tested, as step 2 / step 3 of its log (step 2: the
model refined in each subgroup of the pseudo-symmetric group; step 3: the best of those
re-symmetrised towards the higher groups). "-" not refined in that step; groups are numbered as in
the log, so two columns with one name are different subgroups of one type.

| data, free set | starting R / R-free | P 1 (#1) | P 32 (#2) | P 32 (#3) | P 32 (#4) | P 32 (#5) | C 1 2 1 (#7) | P 32 1 2 (#13) | ZANUDA prefers | keeps deposited group |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|:--|:--|
| rugnux, free set 0 | 0.3424 / 0.3413 | 0.3586 / 0.3581 | 0.3569 / 0.3583 | 0.4725 / - |  | 0.4652 / - | 0.4718 / - | 0.5290 / 0.5285 | P 32 | yes |
| rugnux, free set 1 | 0.3421 / 0.3463 | 0.3654 / 0.3652 | 0.3663 / 0.3692 | 0.4722 / - |  | 0.4765 / - | 0.4783 / - | 0.5137 / 0.5208 | P 32 | yes |
| rugnux, free set 2 | 0.3422 / 0.3446 | 0.3677 / 0.3676 | 0.3667 / 0.3687 | 0.4777 / - |  | 0.4671 / - | 0.4870 / - | 0.5047 / 0.5061 | P 32 | yes |
| depositor's, their free set | 0.2915 / 0.3148 | 0.3304 / 0.3311 | 0.3308 / 0.3321 |  | 0.4507 / - | 0.4453 / - | 0.4458 / - | 0.4487 / 0.4924 | P 32 | yes |

## POINTLESS

| data | Laue groups (likelihood) | best space group | Laue / absences / total probability |
|:--|:--|:--|:--|
| POINTLESS on rugnux unmerged | P -3 1 m 0.998, C 1 2/m 1 0.001, C 1 2/m 1 0.000 | P 31 1 2 | 0.998 / 0.961 / 0.959 |
| POINTLESS on depositor's merged | P -3 1 m 0.944, P -3 0.040, P 6/m m m 0.009 | P 31 1 2 | 0.944 / 0.997 / 0.941 |

## Reading

ZANUDA's pseudo-symmetric group is P 32 2 1, 0.87 A from the deposited coordinates. Among the
groups it refines is P 32 1 2, the alternative the row accepts. In every run it keeps P 32. At step 3, P 32 1 2 against P 32 reads 0.5285 / 0.3583, 0.5208 /
0.3692 and 0.5061 / 0.3687 on our three free sets, and 0.4924 / 0.3321 on the depositor's data.
The other subgroups (other P 32 origins, C 2) sit at 0.45-0.48. POINTLESS reads Laue class -31m
on our observations (0.998) and on the depositor's amplitudes (0.94), and picks P 31 1 2 / P 32 1 2.
The 00l reflections not on 3n are weak in our data (mean I/sigma 1.0 over 55), as the 3-fold screw
requires. So the intensities carry 312 symmetry while the deposited six-chain arrangement does
not obey it to within what refinement tolerates. That can be explained by a near-exact
non-crystallographic two-fold, or by a 312 structure whose chains are arranged differently from
the deposited ones. ZANUDA cannot tell these apart.

**Conclusion:** Still open. The intensities read 312 (POINTLESS, and the row's centric-zone test), but the
deposited model forced into P 32 1 2 fails by 0.15 in R-free. The row's `why`, which
says ZANUDA settles on P 32 2 1, predates this result.

These are what the programs found. An exact pseudo-symmetry, a twin or another special effect can
produce any of them, so they bear on which answers the battery accepts, not on whether the
deposition is right.

Programs: CCP4 9.0.014 - POINTLESS 1.14.2, AIMLESS 0.8.2, CTRUNCATE, ZANUDA 1.097 (REFMAC
5.8.0431). Made by `tools/battery/symmetry_evidence.py`; rugnux's observations are the battery
run's own, re-run with the unmerged export (p.hkl identical to the run's).
