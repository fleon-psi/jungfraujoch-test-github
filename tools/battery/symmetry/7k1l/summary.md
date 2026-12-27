# 7k1l: space-group evidence

**No data set decides the screw along c; the row's "unscored, screw undetermined" is consistent with this.**

| | |
|:--|:--|
| Deposition | P 63, 2 polymer chains, d_min 2.25 A, R-free 0.1915; twin laws none declared |
| rugnux (battery run 20261012-0139, rc175 fcbe920) | P 6, d_min 1.909 A |
| Battery row | unscored (screw_undetermined) |

## ZANUDA with the deposited model

R-free after refinement in each group ZANUDA tested, as step 2 / step 3 of its log (step 2: the
model refined in each subgroup of the pseudo-symmetric group; step 3: the best of those
re-symmetrised towards the higher groups). "-" not refined in that step; groups are numbered as in
the log, so two columns with one name are different subgroups of one type.

| data, free set | starting R / R-free | P 1 (#1) | P 1 21 1 (#2) | P 3 (#2) | P 3 (#3) | P 1 21 1 (#3) | P 63 (#4) | ZANUDA prefers | keeps deposited group |
|:--|--:|--:|--:|--:|--:|--:|--:|:--|:--|
| rugnux, free set 0 | 0.3015 / 0.2979 | 0.2915 / 0.2915 | 0.2924 / 0.2931 |  | 0.2914 / - |  | 0.2920 / 0.2921 | P 63 | yes |
| rugnux, free set 1 | 0.3014 / 0.2986 | 0.2968 / 0.2968 | 0.2967 / 0.2969 |  | 0.2955 / - |  | 0.2959 / 0.2949 | P 63 | yes |
| rugnux, free set 2 | 0.3015 / 0.2963 | 0.2934 / 0.2935 | 0.2953 / 0.2959 |  | 0.2933 / - |  | 0.2943 / 0.2955 | P 63 | yes |
| depositor's, their free set | 0.2666 / 0.2823 | 0.2790 / 0.2789 |  | 0.2788 / - |  | 0.2802 / 0.2806 | 0.2781 / 0.2796 | P 63 | yes |

## POINTLESS

| data | Laue groups (likelihood) | best space group | Laue / absences / total probability |
|:--|:--|:--|:--|
| POINTLESS on rugnux unmerged | P 6/m 0.950, P 1 2/m 1 0.023, P -3 0.012 | P 6 | 0.950 / 0.825 / 0.784 |
| POINTLESS on depositor's merged | P 6/m 0.723, P 6/m m m 0.277 | P 63 | 0.723 / 1.000 / 0.723 |

## Reading

Our merge has five 00l reflections, all at noise level, odd and even alike (mean I/sigma -0.7).
The depositor deposited none. So neither data set can tell P 6 from P 63 or the other screws.
POINTLESS on our observations reads Laue class 6/m (0.95) and leans to P 6 (0.78) only because
those five reflections are weak. On the depositor's amplitudes it gives every 6/m group the same
probability. ZANUDA keeps the deposited P 63 on all four data sets (R-free 0.29-0.30 on ours,
0.28 on the depositor's). It cannot weigh a screw, so that rests on the deposited model.

**Conclusion:** No manifest change.

These are what the programs found. An exact pseudo-symmetry, a twin or another special effect can
produce any of them, so they bear on which answers the battery accepts, not on whether the
deposition is right.

Programs: CCP4 9.0.014 - POINTLESS 1.14.2, AIMLESS 0.8.2, CTRUNCATE, ZANUDA 1.097 (REFMAC
5.8.0431). Made by `tools/battery/symmetry_evidence.py`; rugnux's observations are the battery
run's own, re-run with the unmerged export (p.hkl identical to the run's).
