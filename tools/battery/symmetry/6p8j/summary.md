# 6p8j: space-group evidence

**rugnux and the deposition agree (P 21); ZANUDA rejects the orthorhombic group POINTLESS suggests.**

| | |
|:--|:--|
| Deposition | P 1 21 1, 4 polymer chains, d_min 1.47 A, R-free 0.229; twin laws none declared |
| rugnux (battery run 20261012-0139, rc175 fcbe920) | P 1 21 1, d_min 1.348 A |
| Battery row | pass |

## ZANUDA with the deposited model

R-free after refinement in each group ZANUDA tested, as step 2 / step 3 of its log (step 2: the
model refined in each subgroup of the pseudo-symmetric group; step 3: the best of those
re-symmetrised towards the higher groups). "-" not refined in that step; groups are numbered as in
the log, so two columns with one name are different subgroups of one type.

| data, free set | starting R / R-free | P 1 (#1) | P 1 21 1 (#2) | P 21 21 2 (#5) | ZANUDA prefers | keeps deposited group |
|:--|--:|--:|--:|--:|:--|:--|
| rugnux, free set 0 | 0.2901 / 0.2901 | 0.2985 / 0.2984 | 0.2996 / 0.3004 | - / 0.3824 | P 1 21 1 | yes |
| rugnux, free set 1 | 0.2902 / 0.2876 | 0.2964 / 0.2963 | 0.2968 / 0.2972 | - / 0.3851 | P 1 21 1 | yes |
| rugnux, free set 2 | 0.2899 / 0.2935 | 0.3000 / 0.3000 | 0.3009 / 0.3012 | - / 0.3963 | P 1 21 1 | yes |
| depositor's, their free set | 0.2881 / 0.2876 | 0.2941 / 0.2941 | 0.2936 / 0.2944 | - / 0.3974 | P 1 21 1 | yes |

## POINTLESS

| data | Laue groups (likelihood) | best space group | Laue / absences / total probability |
|:--|:--|:--|:--|
| POINTLESS on rugnux unmerged | P m m m 0.667, P 1 2/m 1 0.223, P 1 2/m 1 0.053 | P 21 2 21 | 0.667 / 0.891 / 0.595 |
| POINTLESS on depositor's merged | P m m m 0.847, P 1 2/m 1 0.153 | P 21 2 21 | 0.847 / 0.858 / 0.727 |

## Reading

The twin review flagged this set as twin-like (a pseudo-orthorhombic lattice, beta 90.1). POINTLESS
reads Laue class mmm on both our observations (0.67) and the depositor's amplitudes (0.85), and
proposes P 21 2 21. ZANUDA tests P 21 21 2 as the higher group the model nearly obeys, and it
refines clearly worse: R-free 0.38-0.40 against 0.30 for P 21 on all four data sets. That is a
symmetry of the lattice and of the intensities through a twin, but not of the structure. The axial
reflections agree with the deposited P 21: odd 0k0 (the 152 A unique axis) is absent in our data
(mean I/sigma -1.1 over 55), and odd 00l is strongly present in both data sets, so the 88 A axis
carries no screw.

**Conclusion:** Agreement, confirmed by refinement. No manifest change.

These are what the programs found. An exact pseudo-symmetry, a twin or another special effect can
produce any of them, so they bear on which answers the battery accepts, not on whether the
deposition is right.

Programs: CCP4 9.0.014 - POINTLESS 1.14.2, AIMLESS 0.8.2, CTRUNCATE, ZANUDA 1.097 (REFMAC
5.8.0431). Made by `tools/battery/symmetry_evidence.py`; rugnux's observations are the battery
run's own, re-run with the unmerged export (p.hkl identical to the run's).
