# 6oww: space-group evidence

**ZANUDA prefers P 43 21 2 over P 21 on all four data sets, with lower R-free each time.**

| | |
|:--|:--|
| Deposition | P 1 21 1, 8 polymer chains, d_min 3.8400 A, R-free 0.3401; twin laws none declared |
| rugnux (battery run 20261012-0139, rc175 fcbe920) | P 41 21 2, d_min 2.829 A |
| Battery row | fail (sym_over), accepted alternative P 41 21 2 |

## ZANUDA with the deposited model

R-free after refinement in each group ZANUDA tested, as step 2 / step 3 of its log (step 2: the
model refined in each subgroup of the pseudo-symmetric group; step 3: the best of those
re-symmetrised towards the higher groups). "-" not refined in that step; groups are numbered as in
the log, so two columns with one name are different subgroups of one type.

| data, free set | starting R / R-free | P 1 (#1) | P 1 21 1 (#2) | P 1 21 1 (#3) | P 1 21 1 (#4) | P 21 21 21 (#5) | C 1 2 1 (#6) | P 43 (#7) | C 2 2 21 (#9) | P 43 21 2 (#10) | ZANUDA prefers | keeps deposited group |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|:--|:--|
| rugnux, free set 0 | 0.4304 / 0.4262 | 0.4425 / 0.4429 | 0.4454 / 0.4473 | 0.4307 / - | 0.4267 / - | 0.4346 / 0.4368 | 0.4258 / - | 0.4193 / - | 0.4206 / - | 0.4289 / 0.4299 | P 43 21 2 | no |
| rugnux, free set 1 | 0.4306 / 0.4221 | 0.4315 / 0.4334 | 0.4339 / 0.4370 | 0.4178 / - | 0.4187 / - | 0.4228 / 0.4262 | 0.4189 / - | 0.4091 / - | 0.4152 / - | 0.4199 / 0.4249 | P 43 21 2 | no |
| rugnux, free set 2 | 0.4304 / 0.4262 | 0.4345 / 0.4332 | 0.4360 / 0.4351 | 0.4187 / - | 0.4181 / - | 0.4205 / 0.4220 | 0.4180 / - | 0.4060 / - | 0.4107 / - | 0.4140 / 0.4139 | P 43 21 2 | no |
| depositor's, their free set | 0.3277 / 0.3515 | 0.3608 / 0.3601 | 0.3593 / 0.3591 | 0.3539 / - | 0.3454 / - | 0.3531 / 0.3521 | 0.3397 / - | 0.3394 / - | 0.3325 / - | 0.3427 / 0.3334 | P 43 21 2 | no |

## POINTLESS

| data | Laue groups (likelihood) | best space group | Laue / absences / total probability |
|:--|:--|:--|:--|
| POINTLESS on rugnux unmerged | P 4/m m m 0.983, P m m m 0.009, C m m m 0.006 | P 41 21 2 | 0.983 / 0.888 / 0.872 |
| POINTLESS on depositor's merged | P 4/m m m 0.999, P m m m 0.001, P 1 2/m 1 0.000 | P 41 21 2 | 0.999 / 0.492 / 0.491 |

## Reading

The deposited eight-chain model nearly obeys the added operators: ZANUDA's pseudo-symmetric group
is P 43 21 2, 0.08 A from the deposited coordinates. ZANUDA refines every subgroup and prefers
P 43 21 2 to P 21 on all four data sets, and here R-free agrees. At step 3, P 43 21 2 against the
deposited P 21 subgroup reads 0.4299 / 0.4473, 0.4249 / 0.4370 and 0.4139 / 0.4351 on our three
free sets (our data reach 2.83 A; the model was refined to 3.84 A). On the depositor's own data it
reads 0.3334 / 0.3591, with an eighth of the parameters. POINTLESS reads Laue class 4/mmm on our
unmerged observations (0.98) and on the depositor's merged amplitudes (0.999). It picks
P 41 21 2 from the absences, which cannot tell the hand; the model's hand is P 43 21 2. No twin
is declared. A pseudo-symmetry exact to within these R-free differences would give the same
picture.

**Conclusion:** P 43 21 2 is supported by our data and consistent with the deposited model, and the model fixes
the hand as P 43 21 2. An exact pseudo-symmetry, or another effect these tests cannot see, may
explain the result, so the question stays open. Accepting P 41 21 2 / P 43 21 2 beside the
deposited P 21 is supported.

These are what the programs found. An exact pseudo-symmetry, a twin or another special effect can
produce any of them, so they bear on which answers the battery accepts, not on whether the
deposition is right.

Programs: CCP4 9.0.014 - POINTLESS 1.14.2, AIMLESS 0.8.2, CTRUNCATE, ZANUDA 1.097 (REFMAC
5.8.0431). Made by `tools/battery/symmetry_evidence.py`; rugnux's observations are the battery
run's own, re-run with the unmerged export (p.hkl identical to the run's).
