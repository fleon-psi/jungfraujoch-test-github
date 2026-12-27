# 7orr: space-group evidence

**The intensities cannot separate I 2 3 from I 21 3, as the battery already scores it; the deposited model (I 21 3) is consistent.**

| | |
|:--|:--|
| Deposition | I 21 3, 1 polymer chains, d_min 1.7900 A, R-free 0.1844; twin laws none declared |
| rugnux (battery run 20261012-0139, rc175 fcbe920) | I 2 3, d_min 1.635 A |
| Battery row | pass |

## ZANUDA with the deposited model

R-free after refinement in each group ZANUDA tested, as step 2 / step 3 of its log (step 2: the
model refined in each subgroup of the pseudo-symmetric group; step 3: the best of those
re-symmetrised towards the higher groups). "-" not refined in that step; groups are numbered as in
the log, so two columns with one name are different subgroups of one type.

| data, free set | starting R / R-free | P 1 (#1) | H 3 (#2) | C 1 2 1 (#3) | C 1 2 1 (#4) | H 3 (#4) | H 3 (#5) | I 21 21 21 (#8) | I 21 21 21 (#9) | I 21 3 (#10) | ZANUDA prefers | keeps deposited group |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|:--|:--|
| rugnux, free set 0 | 0.2839 / 0.2799 | 0.2837 / 0.2837 | 0.2833 / - |  | 0.2851 / - |  | - / 0.2852 | 0.2866 / - |  | 0.2870 / 0.2886 | I 21 3 | yes |
| rugnux, free set 1 | 0.2833 / 0.2923 | 0.2995 / 0.2994 | 0.2987 / - |  | 0.2987 / 0.3002 |  |  | 0.3016 / 0.3023 |  | 0.3009 / 0.3007 | I 21 3 | yes |
| rugnux, free set 2 | 0.2835 / 0.2887 | 0.2927 / 0.2925 | 0.2929 / - |  | 0.2942 / - |  | - / 0.2905 | 0.2964 / - |  | 0.2952 / 0.2914 | I 21 3 | yes |
| depositor's, their free set | 0.2734 / 0.2671 | 0.2720 / 0.2721 | 0.2696 / - | 0.2727 / - |  | - / 0.2697 |  |  | 0.2751 / - | 0.2742 / 0.2707 | I 21 3 | yes |

## POINTLESS

| data | Laue groups (likelihood) | best space group | Laue / absences / total probability |
|:--|:--|:--|:--|
| POINTLESS on rugnux unmerged | I m -3 1.000, I m m m 0.000, I 1 2/m 1 0.000 | I 2 3 | 1.000 / 1.000 / 1.000 |
| POINTLESS on depositor's merged | I m -3 0.946, I m -3 m 0.054 | I 21 3 | 0.946 / 1.000 / 0.946 |

## Reading

I 2 3 and I 21 3 have the same reflection conditions: the body centring already removes every
odd-order axial reflection. POINTLESS gives them equal probability on both our observations and
the depositor's amplitudes (Laue class m-3 at 1.00 and 0.95). ZANUDA's pseudo-symmetric group is
I 21 3 itself, so it never tests I 2 3, which would be a different structure rather than a
subgroup. It keeps I 21 3 on all four data sets (R-free 0.29-0.30 on ours, 0.27 on the
depositor's). The choice rests on the deposited model, refined in I 21 3 to R-free 0.184.

**Conclusion:** No manifest change. The row passes as indistinguishable from the intensities, and the deposited
model decides the group.

These are what the programs found. An exact pseudo-symmetry, a twin or another special effect can
produce any of them, so they bear on which answers the battery accepts, not on whether the
deposition is right.

Programs: CCP4 9.0.014 - POINTLESS 1.14.2, AIMLESS 0.8.2, CTRUNCATE, ZANUDA 1.097 (REFMAC
5.8.0431). Made by `tools/battery/symmetry_evidence.py`; rugnux's observations are the battery
run's own, re-run with the unmerged export (p.hkl identical to the run's).
