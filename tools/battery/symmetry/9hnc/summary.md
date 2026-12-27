# 9hnc: space-group evidence

**The depositor's axial reflections support the deposited P 2 (no screw along b); in both data sets odd-order reflections are weak along every axis, so absence statistics favour P 21 without deciding it.**

| | |
|:--|:--|
| Deposition | P 1 2 1, 16 polymer chains, d_min 1.879 A, R-free 0.2111; twin laws -h,-k,l 0.0602, K,  H, -L 0.0561, -K, -H, -L 0.0591 |
| rugnux (battery run 20261012-0139, rc175 fcbe920) | P 1 21 1, d_min 1.635 A |
| Battery row | fail (sym_screw) |

## ZANUDA with the deposited model

R-free after refinement in each group ZANUDA tested, as step 2 / step 3 of its log (step 2: the
model refined in each subgroup of the pseudo-symmetric group; step 3: the best of those
re-symmetrised towards the higher groups). "-" not refined in that step; groups are numbered as in
the log, so two columns with one name are different subgroups of one type.

| data, free set | starting R / R-free | P 1 (#1) | P 1 2 1 (#2) | P 41 2 2 (#10) | ZANUDA prefers | keeps deposited group |
|:--|--:|--:|--:|--:|:--|:--|
| rugnux, free set 0 | 0.3024 / 0.3005 | 0.3071 / 0.3071 | 0.3074 / 0.3075 | - / 0.4077 | P 1 2 1 | yes |
| rugnux, free set 1 | 0.3023 / 0.3030 | 0.3106 / 0.3106 | 0.3105 / 0.3105 | - / 0.4092 | P 1 2 1 | yes |
| rugnux, free set 2 | 0.3022 / 0.3038 | 0.3116 / 0.3117 | 0.3119 / 0.3120 | - / 0.4120 | P 1 2 1 | yes |
| depositor's, their free set | 0.2587 / 0.2777 | 0.2885 / 0.2885 | 0.2887 / 0.2890 | - / 0.3964 | P 1 2 1 | yes |

## POINTLESS

| data | Laue groups (likelihood) | best space group | Laue / absences / total probability |
|:--|:--|:--|:--|
| POINTLESS on rugnux unmerged | P 1 2/m 1 0.748, P m m m 0.081, P -1 0.073 | P 1 21 1 | 0.748 / 0.964 / 0.721 |
| POINTLESS on depositor's merged | P 1 2/m 1 0.883, P m m m 0.117, P 4/m m m 0.000 | P 1 21 1 | 0.883 / 0.973 / 0.859 |

## Reading

ZANUDA cannot weigh the screw. It keeps the deposited P 1 2 1 on all four data sets (R-free
0.31 on ours, 0.29 on the depositor's). The only higher group the 16 chains nearly obey,
P 41 2 2 in this pseudo-tetragonal cell, refines to R-free 0.40-0.41. The axial reflections
(`axial_reflections.txt`, b unique) show the difficulty. In both data sets the odd-order
reflections are weak along all three axes, not only along b: in our merge the mean I/sigma of
odd h00, 0k0 and 00l is 0.9, 1.3 and 2.2, against 7.4, 9.0 and 5.4 overall. That is the pattern
of a pseudo-translation, not of a screw. Odd 0k0 are nonetheless measurably present: 7 of 34
above 3 sigma in ours, and 26 of 32 in the depositor's data (mean F/sigma 12.6, against 35.7
overall). POINTLESS prefers P 21 on both our observations (0.96) and the depositor's amplitudes
(0.97), reading the general weakness as absence.

**Conclusion:** Nothing here supports accepting P 21 beyond the absence statistics, which a pseudo-translation
can mislead. The failure stands; no alternative is proposed.

These are what the programs found. An exact pseudo-symmetry, a twin or another special effect can
produce any of them, so they bear on which answers the battery accepts, not on whether the
deposition is right.

Programs: CCP4 9.0.014 - POINTLESS 1.14.2, AIMLESS 0.8.2, CTRUNCATE, ZANUDA 1.097 (REFMAC
5.8.0431). Made by `tools/battery/symmetry_evidence.py`; rugnux's observations are the battery
run's own, re-run with the unmerged export (p.hkl identical to the run's).
