# 8xtg: space-group evidence

**Open: ZANUDA prefers P 32 2 1 on every data set; R-free favours P 32 on every one.**

| | |
|:--|:--|
| Deposition | P 32, 6 polymer chains, d_min 2.00 A, R-free 0.2112; twin laws none declared |
| rugnux (battery run 20261012-0139, rc175 fcbe920) | P 31 2 1, d_min 1.55 A |
| Battery row | pass (accepted_alternative), accepted alternative P 31 2 1 |

## ZANUDA with the deposited model

R-free after refinement in each group ZANUDA tested, as step 2 / step 3 of its log (step 2: the
model refined in each subgroup of the pseudo-symmetric group; step 3: the best of those
re-symmetrised towards the higher groups). "-" not refined in that step; groups are numbered as in
the log, so two columns with one name are different subgroups of one type.

| data, free set | starting R / R-free | P 1 (#1) | P 32 (#2) | C 1 2 1 (#3) | P 32 2 1 (#6) | ZANUDA prefers | keeps deposited group |
|:--|--:|--:|--:|--:|--:|:--|:--|
| rugnux, free set 0 | 0.3149 / 0.3141 | 0.3126 / 0.3126 | 0.3122 / 0.3121 | 0.3185 / - | 0.3204 / 0.3183 | P 32 2 1 | no |
| rugnux, free set 1 | 0.3148 / 0.3164 | 0.3162 / 0.3162 | 0.3162 / 0.3167 | 0.3230 / - | 0.3255 / 0.3245 | P 32 2 1 | no |
| rugnux, free set 2 | 0.3148 / 0.3163 | 0.3169 / 0.3168 | 0.3166 / 0.3174 | 0.3260 / - | 0.3291 / 0.3267 | P 32 2 1 | no |
| depositor's, their free set | 0.2861 / 0.3025 | 0.2976 / 0.2976 | 0.2972 / 0.2966 | 0.3189 / - | 0.3203 / 0.3160 | P 32 2 1 | no |

## POINTLESS

| data | Laue groups (likelihood) | best space group | Laue / absences / total probability |
|:--|:--|:--|:--|
| POINTLESS on rugnux unmerged | P -3 m 1 0.978, C 1 2/m 1 0.007, P -3 0.005 | P 31 2 1 | 0.978 / 0.963 / 0.941 |
| POINTLESS on depositor's merged | P -3 m 1 0.882, P -3 0.101, P -3 1 m 0.007 | P 31 2 1 | 0.882 / 0.997 / 0.879 |

## Reading

The deposited six chains nearly obey the P 32 2 1 two-fold: ZANUDA's pseudo-symmetric group is
P 32 2 1, 1.2 A from the deposited coordinates. ZANUDA prefers P 32 2 1 on all four data sets, by
its rule of keeping the highest symmetry that holds up. R-free goes the
other way every time. At step 3, P 32 2 1 against P 32 reads 0.3183 / 0.3121, 0.3245 / 0.3167
and 0.3267 / 0.3174 on our three free sets, and 0.3160 / 0.2966 on the depositor's data: +0.006
to +0.019 for the higher group, with half the parameters. POINTLESS reads -3m1 on our
observations (0.98) and on the depositor's amplitudes (0.88).

**Conclusion:** Both remain acceptable. R-free sides with P 32, consistent with the row's `why`. ZANUDA's
preference for the higher group is worth adding there. A pseudo-symmetry exact to 1.2 A or a
partial twin can explain either reading, so the question stays open.

These are what the programs found. An exact pseudo-symmetry, a twin or another special effect can
produce any of them, so they bear on which answers the battery accepts, not on whether the
deposition is right.

Programs: CCP4 9.0.014 - POINTLESS 1.14.2, AIMLESS 0.8.2, CTRUNCATE, ZANUDA 1.097 (REFMAC
5.8.0431). Made by `tools/battery/symmetry_evidence.py`; rugnux's observations are the battery
run's own, re-run with the unmerged export (p.hkl identical to the run's).
