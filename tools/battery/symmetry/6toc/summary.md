# 6toc: space-group evidence

**Open: ZANUDA prefers P 42 2 2 on every data set; R-free does not agree between free sets.**

| | |
|:--|:--|
| Deposition | P 42, 2 polymer chains, d_min 1.853 A, R-free 0.2650; twin laws -K, -H, -L 0.4947 |
| rugnux (battery run 20261012-0139, rc175 fcbe920) | P 42 2 2, d_min 1.646 A |
| Battery row | pass (accepted_alternative), accepted alternative P 42 2 2 |

## ZANUDA with the deposited model

R-free after refinement in each group ZANUDA tested, as step 2 / step 3 of its log (step 2: the
model refined in each subgroup of the pseudo-symmetric group; step 3: the best of those
re-symmetrised towards the higher groups). "-" not refined in that step; groups are numbered as in
the log, so two columns with one name are different subgroups of one type.

| data, free set | starting R / R-free | P 1 (#1) | P 1 2 1 (#2) | P 42 (#3) | P 1 2 1 (#4) | C 1 2 1 (#5) | C 2 2 2 (#7) | P 2 2 2 (#9) | P 42 2 2 (#10) | ZANUDA prefers | keeps deposited group |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:--|:--|
| rugnux, free set 0 | 0.2952 / 0.2796 | 0.2749 / 0.2741 | 0.2740 / 0.2739 | 0.2661 / 0.2654 | 0.2702 / - | 0.2573 / - | 0.2564 / - | 0.2666 / - | 0.2563 / 0.2572 | P 42 2 2 | no |
| rugnux, free set 1 | 0.2944 / 0.2928 | 0.2775 / 0.2683 | 0.2795 / 0.2785 | 0.2821 / 0.2756 | 0.2699 / - | 0.2646 / - | 0.2603 / - | 0.2786 / - | 0.2839 / 0.2910 | P 42 2 2 | no |
| rugnux, free set 2 | 0.2937 / 0.3059 | 0.2866 / 0.2863 | 0.2870 / 0.2883 | 0.2873 / 0.2884 | 0.3010 / - | 0.2989 / - | 0.3079 / - | 0.3068 / - | 0.3148 / 0.3060 | P 42 2 2 | no |
| depositor's, their free set | 0.2757 / 0.3129 | 0.2994 / 0.3001 | 0.2955 / 0.2983 | 0.2925 / 0.2946 | 0.3132 / - | 0.3048 / - | 0.3101 / - | 0.3114 / - | 0.3275 / 0.3112 | P 42 2 2 | no |

## POINTLESS

| data | Laue groups (likelihood) | best space group | Laue / absences / total probability |
|:--|:--|:--|:--|
| POINTLESS on rugnux unmerged | P 4/m m m 0.999, C m m m 0.001, P m m m 0.000 | P 42 2 2 | 0.999 / 0.497 / 0.496 |
| POINTLESS on depositor's merged | P 4/m m m 0.963, P 4/m 0.037 | P 42 2 2 | 0.963 / 0.849 / 0.817 |

## Reading

ZANUDA's pseudo-symmetric group is P 42 2 2: the deposited model obeys the added two-fold to
0.09 A. It prefers P 42 2 2 on all four data sets, by its rule of keeping the highest symmetry whose
refinement holds up. R-free alone does not settle it.
At step 3, P 42 2 2 against P 42 reads 0.2572 / 0.2654 on our free set 0, 0.2910 / 0.2756 on free
set 1, 0.3060 / 0.2884 on free set 2 and 0.3112 / 0.2946 on the depositor's data. That is one
case for the higher group by 0.008 and three against it by 0.015-0.018, with half the parameters
on its side. POINTLESS reads Laue class 4/mmm on our unmerged observations (0.999) and on the
depositor's merged data (0.96). The deposition itself declares the twin law -k,-h,-l at 0.49, and
at that fraction a twin is indistinguishable from 422 in the intensities.

**Conclusion:** P 42 2 2 is consistent with our data and the deposited model, and so is P 42. The R-free
differences lie within the free-set spread, and an exact pseudo-symmetry or a twin at 0.5 could
explain all of it, so the question stays open. Both answers stay acceptable, as the row already says.

These are what the programs found. An exact pseudo-symmetry, a twin or another special effect can
produce any of them, so they bear on which answers the battery accepts, not on whether the
deposition is right.

Programs: CCP4 9.0.014 - POINTLESS 1.14.2, AIMLESS 0.8.2, CTRUNCATE, ZANUDA 1.097 (REFMAC
5.8.0431). Made by `tools/battery/symmetry_evidence.py`; rugnux's observations are the battery
run's own, re-run with the unmerged export (p.hkl identical to the run's).
