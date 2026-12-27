# 5ebi: space-group evidence

**ZANUDA cannot judge this set: its refinement does not reproduce the deposited fit.**

| | |
|:--|:--|
| Deposition | P 1 21 1, 8 polymer chains, d_min 1.09 A, R-free 0.169; twin laws L, -K, H 0.103, H+L, -K, -L 0.275, L, K, -H-L 0.113, -H-L, K, H 0.110, -H, -K, H+L 0.121 |
| rugnux (battery run 20261012-0139, rc175 fcbe920) | C 2 2 21, d_min 0.863 A |
| Battery row | fail (sym_over) |

## ZANUDA with the deposited model

R-free after refinement in each group ZANUDA tested, as step 2 / step 3 of its log (step 2: the
model refined in each subgroup of the pseudo-symmetric group; step 3: the best of those
re-symmetrised towards the higher groups). "-" not refined in that step; groups are numbered as in
the log, so two columns with one name are different subgroups of one type.

| data, free set | starting R / R-free | P 1 (#1) | P 1 21 1 (#2) | P 1 21 1 (#4) | ZANUDA prefers | keeps deposited group |
|:--|--:|--:|--:|--:|:--|:--|
| rugnux, free set 0 | 0.5615 / 0.5686 | 0.5107 / 0.5162 | 0.5077 / 0.4981 | 0.5295 / - | P 1 21 1 | yes |
| rugnux, free set 1 | 0.5620 / 0.5586 | 0.5164 / 0.5150 | 0.5300 / 0.5136 | 0.5268 / - | P 1 21 1 | yes |
| rugnux, free set 2 | 0.5619 / 0.5602 | 0.5259 / 0.5249 | 0.5294 / 0.5278 | 0.5316 / - | P 1 21 1 | yes |
| depositor's, their free set | 0.5457 / 0.5507 | 0.5095 / 0.5106 | 0.5045 / 0.5341 | 0.5027 / - | P 1 | no |

## POINTLESS

| data | Laue groups (likelihood) | best space group | Laue / absences / total probability |
|:--|:--|:--|:--|
| POINTLESS on rugnux unmerged | C m m m 0.950, P 6/m m m 0.021, C 1 2/m 1 0.006 | C 2 2 21 | 0.950 / 0.889 / 0.845 |
| POINTLESS on depositor's merged | P 6/m m m 0.697, C m m m 0.235, C m m m 0.019 | P 63 2 2 | 0.697 / 0.999 / 0.696 |

## Reading

The deposited model (R-free 0.169, refined with six twin domains) refines in ZANUDA's REFMAC runs
to R 0.50-0.56 on both data sets. That is far outside ZANUDA's premise of a model refined to
R-free around 0.40 or better, so its verdicts here carry no weight. Its pseudo-symmetric group is
monoclinic in every run, so C 2 2 21 is never tested. POINTLESS reads Cmmm on our unmerged
observations (0.95). On the depositor's amplitudes it reads 6/mmm (0.70), the pseudo-hexagonal
metric of the cell.

**Conclusion:** No external verdict. The set stays as the reviews left it: six twin domains, undecidable from the
intensities.

These are what the programs found. An exact pseudo-symmetry, a twin or another special effect can
produce any of them, so they bear on which answers the battery accepts, not on whether the
deposition is right.

Programs: CCP4 9.0.014 - POINTLESS 1.14.2, AIMLESS 0.8.2, CTRUNCATE, ZANUDA 1.097 (REFMAC
5.8.0431). Made by `tools/battery/symmetry_evidence.py`; rugnux's observations are the battery
run's own, re-run with the unmerged export (p.hkl identical to the run's).
