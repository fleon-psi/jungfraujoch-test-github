# 3r6o: space-group evidence

**The deposited I 41 is supported; the deposited model gives I 41 2 2 no support.**

| | |
|:--|:--|
| Deposition | I 41, 1 polymer chains, d_min 1.95 A, R-free 0.185; twin laws none declared |
| rugnux (battery run 20261012-0139, rc175 fcbe920) | I 41 2 2, d_min 1.532 A |
| Battery row | fail (sym_over) |

## ZANUDA with the deposited model

R-free after refinement in each group ZANUDA tested, as step 2 / step 3 of its log (step 2: the
model refined in each subgroup of the pseudo-symmetric group; step 3: the best of those
re-symmetrised towards the higher groups). "-" not refined in that step; groups are numbered as in
the log, so two columns with one name are different subgroups of one type.

| data, free set | starting R / R-free | P 1 (#1) | C 1 2 1 (#2) | I 41 (#3) | ZANUDA prefers | keeps deposited group |
|:--|--:|--:|--:|--:|:--|:--|
| rugnux, free set 0 | 0.2933 / 0.2862 | 0.3121 / 0.3120 | 0.3171 / - | 0.3187 / 0.3253 | I 41 | yes |
| rugnux, free set 1 | 0.2931 / 0.2906 | 0.3194 / 0.3194 | 0.3206 / - | 0.3227 / 0.3272 | I 41 | yes |
| rugnux, free set 2 | 0.2932 / 0.2892 | 0.3207 / 0.3210 | 0.3253 / - | 0.3265 / 0.3347 | I 41 | yes |
| depositor's, their free set | 0.2435 / 0.2691 | 0.2732 / 0.2730 | 0.2776 / - | 0.2773 / 0.2768 | I 41 | yes |

## POINTLESS

| data | Laue groups (likelihood) | best space group | Laue / absences / total probability |
|:--|:--|:--|:--|
| POINTLESS on rugnux unmerged | I 4/m 0.454, I 4/m m m 0.268, F m m m 0.089 | I 41 | 0.454 / 0.887 / 0.403 |
| POINTLESS on depositor's merged | I 4/m 0.953, I 4/m m m 0.047 | I 41 | 0.953 / 0.991 / 0.945 |

## Reading

The asymmetric unit holds one chain, and the model has no global pseudo-symmetry: ZANUDA's
pseudo-symmetric group is I 41 itself, so it tests only I 41 and its subgroups. It keeps I 41 on
all four data sets (R-free 0.325-0.335 on ours, 0.277 on the depositor's). I 41 2 2 doubles the
operators, so the single chain would have to lie on a crystallographic two-fold. That is not
possible for this chain, so the content rules the higher group out. POINTLESS agrees with the
deposition on the depositor's data (4/m at 0.95) and, more weakly, on our own observations (4/m
at 0.45, 4/mmm at 0.27). Our merge reads 4/mmm because the added operator correlates where it
should not, which is twin-like. Whether these images are the deposited crystal is not checked
here.

**Conclusion:** Nothing here supports accepting I 41 2 2. The row's failure stands; no alternative is
proposed. Twinning or another effect that makes our merge read 4/mmm may explain rugnux's
result.

These are what the programs found. An exact pseudo-symmetry, a twin or another special effect can
produce any of them, so they bear on which answers the battery accepts, not on whether the
deposition is right.

Programs: CCP4 9.0.014 - POINTLESS 1.14.2, AIMLESS 0.8.2, CTRUNCATE, ZANUDA 1.097 (REFMAC
5.8.0431). Made by `tools/battery/symmetry_evidence.py`; rugnux's observations are the battery
run's own, re-run with the unmerged export (p.hkl identical to the run's).
