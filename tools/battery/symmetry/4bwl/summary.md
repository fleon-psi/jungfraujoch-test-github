# 4bwl: space-group evidence

**The deposited P 21 with a near-perfect twin is supported; the deposited model gives C 2 2 21 no support.**

| | |
|:--|:--|
| Deposition | P 1 21 1, 4 polymer chains, d_min 2.00 A, R-free 0.23490; twin laws -H, -K, H+L 0.488 |
| rugnux (battery run 20261012-0139, rc175 fcbe920) | C 2 2 21, d_min 1.681 A |
| Battery row | fail (sym_over) |

## ZANUDA with the deposited model

R-free after refinement in each group ZANUDA tested, as step 2 / step 3 of its log (step 2: the
model refined in each subgroup of the pseudo-symmetric group; step 3: the best of those
re-symmetrised towards the higher groups). "-" not refined in that step; groups are numbered as in
the log, so two columns with one name are different subgroups of one type.

| data, free set | starting R / R-free | P 1 (#1) | P 1 21 1 (#2) | ZANUDA prefers | keeps deposited group |
|:--|--:|--:|--:|:--|:--|
| rugnux, free set 0 | 0.3538 / 0.3462 | 0.3511 / 0.3509 | 0.3525 / 0.3544 | P 1 21 1 | yes |
| rugnux, free set 1 | 0.3536 / 0.3502 | 0.3577 / 0.3575 | 0.3593 / 0.3634 | P 1 21 1 | yes |
| rugnux, free set 2 | 0.3538 / 0.3452 | 0.3459 / 0.3460 | 0.3466 / 0.3500 | P 1 21 1 | yes |
| depositor's, their free set | 0.2196 / 0.2536 | 0.2598 / 0.2601 | 0.2616 / 0.2619 | P 1 21 1 | yes |

## POINTLESS

| data | Laue groups (likelihood) | best space group | Laue / absences / total probability |
|:--|:--|:--|:--|
| POINTLESS on rugnux unmerged | C m m m 0.920, C 1 2/m 1 0.026, C 1 2/m 1 0.026 | C 2 2 21 | 0.920 / 0.960 / 0.883 |
| POINTLESS on depositor's merged | P 1 2/m 1 0.987, C m m m 0.013 | P 1 21 1 | 0.987 / 0.997 / 0.984 |

## Reading

ZANUDA's pseudo-symmetric group is P 21 itself. None of the operators C 2 2 21 would add maps the
four chains onto the crystal within 3 A C-alpha r.m.s.d., so the extra two-fold is a twin law
(-h,-k,h+l, deposited fraction 0.49) and not a symmetry of the content. ZANUDA keeps P 21 on all
four data sets. POINTLESS on our unmerged observations reads Laue class mmm, C-centred (0.92),
which is what a twin this close to 0.5 produces. The depositor's amplitudes read monoclinic
(2/m, 0.99) although the entry declares that twin fraction. They can only be detwinned
amplitudes, so they cannot test the twin operator either way.

**Conclusion:** The intensities alone cannot decide this set; the deposited model favours P 21 and a twin. The
failure stands; no alternative is proposed.

These are what the programs found. An exact pseudo-symmetry, a twin or another special effect can
produce any of them, so they bear on which answers the battery accepts, not on whether the
deposition is right.

Programs: CCP4 9.0.014 - POINTLESS 1.14.2, AIMLESS 0.8.2, CTRUNCATE, ZANUDA 1.097 (REFMAC
5.8.0431). Made by `tools/battery/symmetry_evidence.py`; rugnux's observations are the battery
run's own, re-run with the unmerged export (p.hkl identical to the run's).
