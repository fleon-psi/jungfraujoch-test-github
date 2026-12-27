# 8xte: space-group evidence

**ZANUDA keeps the deposited P 32: the deposited model does not obey the two-fold P 32 2 1 adds.**

| | |
|:--|:--|
| Deposition | P 32, 6 polymer chains, d_min 1.99 A, R-free 0.2194; twin laws none declared |
| rugnux (battery run 20261012-0139, rc175 fcbe920) | P 31 2 1, d_min 1.639 A |
| Battery row | pass (accepted_alternative), accepted alternative P 31 2 1 |

## ZANUDA with the deposited model

R-free after refinement in each group ZANUDA tested, as step 2 / step 3 of its log (step 2: the
model refined in each subgroup of the pseudo-symmetric group; step 3: the best of those
re-symmetrised towards the higher groups). "-" not refined in that step; groups are numbered as in
the log, so two columns with one name are different subgroups of one type.

| data, free set | starting R / R-free | P 1 (#1) | P 32 (#2) | P 32 2 1 (#6) | ZANUDA prefers | keeps deposited group |
|:--|--:|--:|--:|--:|:--|:--|
| rugnux, free set 0 | 0.3266 / 0.3282 | 0.3225 / 0.3225 | 0.3222 / 0.3227 | - / 0.5527 | P 32 | yes |
| rugnux, free set 1 | 0.3268 / 0.3243 | 0.3191 / 0.3191 | 0.3188 / 0.3191 | - / 0.5572 | P 32 | yes |
| rugnux, free set 2 | 0.3265 / 0.3288 | 0.3229 / 0.3229 | 0.3230 / 0.3233 | - / 0.5671 | P 32 | yes |
| depositor's, their free set | 0.3026 / 0.3171 | 0.3140 / 0.3141 | 0.3132 / 0.3134 | - / 0.5384 | P 32 | yes |

## POINTLESS

| data | Laue groups (likelihood) | best space group | Laue / absences / total probability |
|:--|:--|:--|:--|
| POINTLESS on rugnux unmerged | P -3 m 1 0.998, C 1 2/m 1 0.000, C 1 2/m 1 0.000 | P 31 2 1 | 0.998 / 0.900 / 0.898 |
| POINTLESS on depositor's merged | P -3 m 1 0.938, P -3 0.050, P 6/m m m 0.005 | P 31 2 1 | 0.938 / 0.997 / 0.935 |

## Reading

ZANUDA's pseudo-symmetric group is P 32 itself. Imposing the P 32 2 1 two-fold on the deposited
six chains moves them by 6.1 A r.m.s., and that model refines to R-free 0.54-0.57, against
0.31-0.32 for P 32, on all four data sets. ZANUDA keeps P 32 each time. So the deposited chains are
not arranged 321-symmetrically even approximately. A P 3x 2 1 description would need a different
arrangement of the chains, and ZANUDA cannot test that: it starts from the model it is given. POINTLESS reads Laue class -3m1 on our observations (0.998) and
on the depositor's amplitudes (0.94); a perfect merohedral twin of P 32 gives that too. ZANUDA's
P 32 refinements reach R-free 0.31-0.32 against the deposited 0.219. By the row's `why`, the
deposited R values reproduce only with an undeclared twin law at alpha = 0.5.

**Conclusion:** The deposited model gives no support to the higher group. That leaves P 3x 2 1 open, because a
model built in that group was never tested here. The accepted alternative remains
defensible on the intensity evidence its `why` cites, but "ours being the better supported" is
not borne out by ZANUDA.

These are what the programs found. An exact pseudo-symmetry, a twin or another special effect can
produce any of them, so they bear on which answers the battery accepts, not on whether the
deposition is right.

Programs: CCP4 9.0.014 - POINTLESS 1.14.2, AIMLESS 0.8.2, CTRUNCATE, ZANUDA 1.097 (REFMAC
5.8.0431). Made by `tools/battery/symmetry_evidence.py`; rugnux's observations are the battery
run's own, re-run with the unmerged export (p.hkl identical to the run's).
