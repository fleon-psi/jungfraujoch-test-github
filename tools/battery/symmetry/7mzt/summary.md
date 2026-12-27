# 7mzt: space-group evidence

**No data set decides the screw along c; the row's "unscored, screw undetermined" is right.**

| | |
|:--|:--|
| Deposition | P 21 21 2, 3 polymer chains, d_min 4.07 A, R-free 0.3725; twin laws none declared |
| rugnux (battery run 20261012-0139, rc175 fcbe920) | P 21 21 21, d_min 3.176 A |
| Battery row | unscored (screw_undetermined) |

## ZANUDA with the deposited model

R-free after refinement in each group ZANUDA tested, as step 2 / step 3 of its log (step 2: the
model refined in each subgroup of the pseudo-symmetric group; step 3: the best of those
re-symmetrised towards the higher groups). "-" not refined in that step; groups are numbered as in
the log, so two columns with one name are different subgroups of one type.

| data, free set | starting R / R-free | P 1 (#1) | P 1 21 1 (#2) | P 1 2 1 (#2) | P 1 2 1 (#3) | P 1 21 1 (#3) | P 1 21 1 (#4) | P 21 21 2 (#5) | ZANUDA prefers | keeps deposited group |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|:--|:--|
| rugnux, free set 0 | 0.4924 / 0.4950 | 0.4924 / 0.4924 | 0.4956 / - |  | 0.5111 / 0.4886 |  | 0.5046 / - | 0.5002 / 0.4966 | P 21 21 2 | yes |
| rugnux, free set 1 | 0.4923 / 0.4967 | 0.4794 / 0.4795 | 0.4834 / - |  | 0.4790 / 0.4796 |  | 0.4814 / - | 0.4860 / 0.4870 | P 21 21 2 | yes |
| rugnux, free set 2 | 0.4925 / 0.4934 | 0.4763 / 0.4761 | 0.4782 / - |  | 0.4706 / 0.4713 |  | 0.4754 / - | 0.4772 / 0.4732 | P 21 21 2 | yes |
| depositor's, their free set | 0.4127 / 0.4022 | 0.4220 / 0.4230 |  | 0.4226 / 0.4293 |  | 0.4204 / - | 0.4258 / - | 0.4290 / 0.4401 | P 21 21 2 | yes |

## POINTLESS

| data | Laue groups (likelihood) | best space group | Laue / absences / total probability |
|:--|:--|:--|:--|
| POINTLESS on rugnux unmerged | P 1 2/m 1 0.412, P -1 0.259, P 1 2/m 1 0.181 | P 1 | 0.259 / 1.000 / 0.259 |
| POINTLESS on depositor's merged | P m m m 1.000 | P 21 21 2 | 1.000 / 0.994 / 0.994 |

## Reading

The deposition is a 4 A structure with R-free 0.37. ZANUDA keeps P 21 21 2 on all four data sets,
but its R-free is 0.47-0.50 on ours and 0.42-0.44 on the depositor's, near the edge of what it
can judge, and it cannot weigh a screw in any case. In `axial_reflections.txt`, all 31 00l
reflections in our merge are at noise level, even and odd alike (mean I/sigma 0.0). The depositor
deposited no 00l reflections at all. So no data set can tell P 21 21 2 from P 21 21 21. POINTLESS
on our observations does not even settle the Laue class (2/m 0.41, -1 0.26) at this resolution.
On the depositor's merged intensities it reads mmm and cannot separate P 21 21 2 from P 21 21 21
(0.994 each).

**Conclusion:** No manifest change.

These are what the programs found. An exact pseudo-symmetry, a twin or another special effect can
produce any of them, so they bear on which answers the battery accepts, not on whether the
deposition is right.

Programs: CCP4 9.0.014 - POINTLESS 1.14.2, AIMLESS 0.8.2, CTRUNCATE, ZANUDA 1.097 (REFMAC
5.8.0431). Made by `tools/battery/symmetry_evidence.py`; rugnux's observations are the battery
run's own, re-run with the unmerged export (p.hkl identical to the run's).
