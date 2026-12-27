# 5ky6: space-group evidence

**The deposited P 21 is supported; rugnux's P 2 has no support in its own data, which measure only five 0k0 reflections, all at noise level.**

| | |
|:--|:--|
| Deposition | P 1 21 1, 4 polymer chains, d_min 1.941 A, R-free 0.2227; twin laws none declared |
| rugnux (battery run 20261012-0139, rc175 fcbe920) | P 1 2 1, d_min 1.5 A |
| Battery row | fail (sym_screw) |

## ZANUDA with the deposited model

R-free after refinement in each group ZANUDA tested, as step 2 / step 3 of its log (step 2: the
model refined in each subgroup of the pseudo-symmetric group; step 3: the best of those
re-symmetrised towards the higher groups). "-" not refined in that step; groups are numbered as in
the log, so two columns with one name are different subgroups of one type.

| data, free set | starting R / R-free | P 1 (#1) | P 1 21 1 (#2) | ZANUDA prefers | keeps deposited group |
|:--|--:|--:|--:|:--|:--|
| rugnux, free set 0 | 0.3312 / 0.3279 | 0.3403 / 0.3407 | 0.3426 / 0.3445 | P 1 21 1 | yes |
| rugnux, free set 1 | 0.3310 / 0.3312 | 0.3421 / 0.3420 | 0.3437 / 0.3454 | P 1 21 1 | yes |
| rugnux, free set 2 | 0.3310 / 0.3305 | 0.3388 / 0.3389 | 0.3392 / 0.3410 | P 1 21 1 | yes |
| depositor's, their free set | 0.2467 / 0.2659 | 0.2877 / 0.2875 | 0.2890 / 0.2905 | P 1 21 1 | yes |

## POINTLESS

| data | Laue groups (likelihood) | best space group | Laue / absences / total probability |
|:--|:--|:--|:--|
| POINTLESS on rugnux unmerged | P 1 2/m 1 0.913, P -1 0.076, C 1 2/m 1 0.004 | P 1 21 1 | 0.913 / 0.762 / 0.696 |
| POINTLESS on depositor's merged | P 1 2/m 1 1.000 | P 1 21 1 | 1.000 / 0.997 / 0.997 |

## Reading

ZANUDA's pseudo-symmetric group is P 21 itself (it tests only P 1 and P 21) and it keeps P 21 on
all four data sets. It cannot weigh the screw (see `axial_reflections.txt`). Our merge has only
five reflections on b (0k0): 2 odd and 3 even, mean I/sigma -0.6 and about 0, so none of them
carries information. The depositor deposited 14 even-order 0k0 reflections, 10 of them above
3 sigma, and no odd ones. POINTLESS on our observations gives P 21 a systematic-absence
probability of 0.76 against 0.24 for P 2, and 0.997 on the depositor's data. rugnux's report
says the space group "follows from the systematic absences" and lists no alternatives.

**Conclusion:** rugnux's P 2 is not supported. The screw along b is undetermined by our data (five weak 0k0
reflections, odd and even alike). The depositor's data and refined model are in P 21, and
POINTLESS on our own observations prefers P 21 (0.76 against 0.24). The failure stands; rugnux
reported the absences as decisive where they are not, which is worth a look on the rugnux side.

These are what the programs found. An exact pseudo-symmetry, a twin or another special effect can
produce any of them, so they bear on which answers the battery accepts, not on whether the
deposition is right.

Programs: CCP4 9.0.014 - POINTLESS 1.14.2, AIMLESS 0.8.2, CTRUNCATE, ZANUDA 1.097 (REFMAC
5.8.0431). Made by `tools/battery/symmetry_evidence.py`; rugnux's observations are the battery
run's own, re-run with the unmerged export (p.hkl identical to the run's).
