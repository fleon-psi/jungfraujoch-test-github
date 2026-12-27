# 8c3e: space-group evidence

**The deposited P 31 2 1 is supported; the deposited model gives a 622 group no support.**

| | |
|:--|:--|
| Deposition | P 31 2 1, 1 polymer chains, d_min 2.10 A, R-free 0.2488; twin laws none declared |
| rugnux (battery run 20261012-0139, rc175 fcbe920) | P 6 2 2, d_min 1.792 A |
| Battery row | fail (sym_over) |

## ZANUDA with the deposited model

R-free after refinement in each group ZANUDA tested, as step 2 / step 3 of its log (step 2: the
model refined in each subgroup of the pseudo-symmetric group; step 3: the best of those
re-symmetrised towards the higher groups). "-" not refined in that step; groups are numbered as in
the log, so two columns with one name are different subgroups of one type.

| data, free set | starting R / R-free | P 1 (#1) | C 1 2 1 (#2) | C 1 2 1 (#3) | P 31 (#5) | P 31 2 1 (#6) | ZANUDA prefers | keeps deposited group |
|:--|--:|--:|--:|--:|--:|--:|:--|:--|
| rugnux, free set 0 | 0.3873 / 0.3927 | 0.4517 / 0.4517 | 0.3985 / - | - / 0.4262 | 0.3943 / - | 0.3888 / 0.4189 | P 31 2 1 | yes |
| rugnux, free set 1 | 0.3876 / 0.3867 | 0.4299 / 0.4095 | 0.4901 / - | - / 0.4031 | 0.4991 / - | 0.3907 / 0.4120 | P 31 2 1 | yes |
| rugnux, free set 2 | 0.3879 / 0.3817 | 0.3968 / 0.3982 | 0.3968 / - |  | 0.3932 / 0.4033 | 0.3968 / 0.4106 | P 31 2 1 | yes |
| depositor's, their free set | 0.3435 / 0.3699 | 0.3552 / 0.3551 | 0.3623 / - | - / 0.3584 | 0.3533 / - | 0.3644 / 0.3649 | P 31 2 1 | yes |

## POINTLESS

| data | Laue groups (likelihood) | best space group | Laue / absences / total probability |
|:--|:--|:--|:--|
| POINTLESS on rugnux unmerged | P 6/m m m 0.722, P -3 m 1 0.083, C m m m 0.072 | P 6 2 2 | 0.722 / 0.914 / 0.660 |
| POINTLESS on depositor's merged | P 6/m m m 0.941, P -3 m 1 0.059 | P 62 2 2 | 0.941 / 0.996 / 0.937 |

## Reading

The asymmetric unit holds one chain, and ZANUDA's pseudo-symmetric group is P 31 2 1 itself. A
622 group doubles the operators and would need the chain on a two-fold. ZANUDA keeps P 31 2 1 on all four
data sets (R-free 0.41-0.42 on ours, 0.365 on the depositor's). Both our observations and the
depositor's intensities read Laue class 6/mmm in POINTLESS (0.72 and 0.94). That is the twin
(the 6/mmm-making operator is a merohedral twin law of P 31 2 1), not crystal symmetry.

**Conclusion:** Nothing here supports accepting a 622 group; a twin explains the 6/mmm intensities. The
failure stands; no alternative is proposed.

These are what the programs found. An exact pseudo-symmetry, a twin or another special effect can
produce any of them, so they bear on which answers the battery accepts, not on whether the
deposition is right.

Programs: CCP4 9.0.014 - POINTLESS 1.14.2, AIMLESS 0.8.2, CTRUNCATE, ZANUDA 1.097 (REFMAC
5.8.0431). Made by `tools/battery/symmetry_evidence.py`; rugnux's observations are the battery
run's own, re-run with the unmerged export (p.hkl identical to the run's).
