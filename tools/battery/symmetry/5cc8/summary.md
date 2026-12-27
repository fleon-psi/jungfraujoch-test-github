# 5cc8: space-group evidence

**The depositor's axial reflections support the deposited P 21 21 2; our own axial reflections do not settle the screw.**

| | |
|:--|:--|
| Deposition | P 21 21 2, 2 polymer chains, d_min 1.7500 A, R-free 0.1936; twin laws none declared |
| rugnux (battery run 20261012-0139, rc175 fcbe920) | P 21 21 21, d_min 1.527 A |
| Battery row | fail (sym_screw) |

## ZANUDA with the deposited model

R-free after refinement in each group ZANUDA tested, as step 2 / step 3 of its log (step 2: the
model refined in each subgroup of the pseudo-symmetric group; step 3: the best of those
re-symmetrised towards the higher groups). "-" not refined in that step; groups are numbered as in
the log, so two columns with one name are different subgroups of one type.

| data, free set | starting R / R-free | P 1 (#1) | P 1 2 1 (#2) | P 1 21 1 (#3) | P 1 21 1 (#4) | P 21 21 2 (#5) | ZANUDA prefers | keeps deposited group |
|:--|--:|--:|--:|--:|--:|--:|:--|:--|
| rugnux, free set 0 | 0.2769 / 0.2825 | 0.3108 / 0.3108 | 0.3091 / 0.3141 | 0.3109 / - | 0.3092 / - | 0.3103 / 0.3171 | P 21 21 2 | yes |
| rugnux, free set 1 | 0.2762 / 0.2981 | 0.3163 / 0.3162 | 0.3171 / 0.3205 | 0.3181 / - | 0.3156 / - | 0.3189 / 0.3236 | P 21 21 2 | yes |
| rugnux, free set 2 | 0.2770 / 0.2803 | 0.2992 / 0.2992 | 0.3002 / 0.3037 | 0.3001 / - | 0.2996 / - | 0.3017 / 0.3068 | P 21 21 2 | yes |
| depositor's, their free set | 0.2760 / 0.2872 | 0.2896 / 0.2896 | 0.2916 / 0.2921 | 0.2907 / - | 0.2922 / - | 0.2948 / 0.2954 | P 21 21 2 | yes |

## POINTLESS

| data | Laue groups (likelihood) | best space group | Laue / absences / total probability |
|:--|:--|:--|:--|
| POINTLESS on rugnux unmerged | P m m m 0.992, P 1 2/m 1 0.003, P 1 2/m 1 0.003 | P 21 21 21 | 0.992 / 0.832 / 0.825 |
| POINTLESS on depositor's merged | P m m m 1.000 | P 21 21 21 | 1.000 / 0.586 / 0.586 |

## Reading

ZANUDA cannot weigh a screw axis: a P 21 21 21 crystal would be a different structure, not a
subgroup of this one. It keeps P 21 21 2 on all four data sets, with the deposited model at
R-free 0.31-0.32 on ours and 0.295 on the depositor's. The axial reflections decide it
(`axial_reflections.txt`, deposited setting, c is the axis in question). The depositor deposited
20 odd-order 00l reflections, and 14 of them are above 3 sigma (F/sigma up to 100). Their mean
is 31, against 80 for the even ones. In our merge, 7 of 13 odd 00l reflections are above 3 sigma,
most near 9 (mean I/sigma 3.5, even 17.7). But 5 of 15 odd h00 reflections are also above
3 sigma, three of them near 9.5, and h00 is a genuine 21 in the deposited group. So our axial
reflections leak along both axes and cannot tell a screw from a two-fold. POINTLESS, weighing all axial zones statistically, prefers P 21 21 21
both on our observations (0.83) and on the depositor's amplitudes (0.59, against 0.41 for the
deposited group).

**Conclusion:** Nothing here supports accepting P 21 21 21. The depositor's 00l reflections of odd order are strongly
present, and our data show odd-order reflections at about 9 sigma on c, and also on a, where the
deposited group itself has a screw. The failure stands; no alternative is proposed.

These are what the programs found. An exact pseudo-symmetry, a twin or another special effect can
produce any of them, so they bear on which answers the battery accepts, not on whether the
deposition is right.

Programs: CCP4 9.0.014 - POINTLESS 1.14.2, AIMLESS 0.8.2, CTRUNCATE, ZANUDA 1.097 (REFMAC
5.8.0431). Made by `tools/battery/symmetry_evidence.py`; rugnux's observations are the battery
run's own, re-run with the unmerged export (p.hkl identical to the run's).
