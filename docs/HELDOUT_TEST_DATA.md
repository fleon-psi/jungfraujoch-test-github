# Held-out test data

Besides the [external test data](EXTERNAL_TEST_DATA.md), which are used every day while `rugnux`
is developed, a second and much larger collection of public rotation datasets is kept apart from
development: the held-out set. It is run only now and then, on a release candidate, and no single
result is used to choose what to change. It measures how `rugnux` does on data that are not used
every day.

The collection counts 1,428 datasets of 1,415 PDB entries. Only datasets with a PDB deposition
are listed here and counted below.

## Why there are no per-dataset results

The value of a held-out set lasts only as long as nothing is tuned against it. If the result
for each dataset were published, or even the datasets that went from failing to passing between
two versions, each would become a target that development could fix one by one, and the
collection would turn into one more development set. So only the totals of a run are reported,
with failures sorted into broad classes, and no number for any single dataset appears on
this page or anywhere else.

What development learns from a held-out run is fixed by protocol. The collection is run rarely, by
one agent instance assigned to it and kept apart from the instances that develop the code, and that rarity is a second protection against tuning. Development
receives the totals published here and nothing per dataset: no dataset name, no per-dataset result
and no failing input has reached it, and no part of the list is run to check a change. When a run
shows a serious problem, the assigned instance writes a general description of it, without any
dataset; a development instance then reproduces the problem in simulated data and fixes it there.
A file that `rugnux` cannot read is the one exception: the assigned instance fixes the format reader
itself. The collection was run in this way on several release candidates of 1.0.0. Because
development learns the general causes of failure, we call the collection held-out rather than
blind.

## Latest run

| | datasets | share |
|---|---|---|
| **RIGHT** | 1,234 | 86.4% |
| **WRONG** | 194 | 13.6% |
| ... wrong space group or lattice | 107 | 7.5% |
| ... R-free too high | 45 | 3.2% |
| ... screw axis left open | 23 | 1.6% |
| ... failure, no result or R-free check not completed | 19 | 1.3% |
| **total** | 1,428 | |

`rugnux` 1.0.2, git `4ba0b6205`, run on 16-17 December 2026.

- **RIGHT** means both of the following:
  - the space group `rugnux` determines from the data agrees with the deposited one;
  - the deposited model fits our data about as well as it fits the depositors' own data.
- The two hands of a space group, such as P 4<sub>1</sub> and P 4<sub>3</sub>, count as the same:
  the merged intensities do not tell them apart.
- **R-free** is checked by running REFMAC for 0 cycles with the deposited model twice: once
  against the data merged by `rugnux`, and once against the data deposited with the entry.
  Both times R-free is taken on the depositors' own free set, the reflections the model was not
  refined against. The model is not refined, so the two numbers compare the data and nothing else.
  A dataset passes when its R-free against our data is no more than 0.02 above that against the
  deposited data.
- **WRONG** means any of the following:
  - a wrong space group or lattice;
  - an R-free more than 0.02 too high;
  - a screw axis `rugnux` reports as undetermined, where the deposited group is among those it offers;
  - no result: `rugnux` failed, or the R-free check could not be completed.

### Earlier figures on this page

#### 87.4%

A first version of this page gave 1,250 of 1,431 datasets (87.4%) for the same run. It took the
R-free against our data on `rugnux`'s own free set. The deposited model was refined against most
of those reflections, so that R-free reads low, and the comparison with the depositors' R-free was
not fair. Three datasets were also counted twice under a second name. The table above corrects both.

#### 90.6%

This page first gave 1,211 of 1,336 datasets (90.6%) for 1.0.0-rc.190. That list had been drawn up by
the instance that runs the collection, after it checked the deposits of the datasets that failed in a
first run (do the images and the PDB entry belong together?). 66 datasets with a PDB entry were left out
then. The datasets that passed were not checked in the same way, so the share was too high. This
concerned the list only: no per-dataset result went to development. 49 of the 66 are counted
now, together with 46 datasets that had been downloaded but never added. The same 1.0.2 run gives 1,199 of 1,333 (89.9%)
on the earlier list without its three double entries; 90.6% was taken with the R-free on `rugnux`'s
own free set, which gives 1,213 for this run. Only figures on the same list can be compared.

17 of the 66 are still left out: for 16, the images or the entry's own data show that the two do not
belong together or that the deposited cell is in doubt, and one has no PDB entry of its own.

## How the datasets are run

Every dataset is run with the same command, with no option for a single dataset:

```
rugnux -o p --no-export-unmerged -N 12 --model <deposited coordinates> --no-refine <input>
```

The deposited model is placed after the data are merged; it does not change the processing.

One sweep is processed for each dataset, by a fixed rule the largest in the deposit. 1,361 of the 1,428
run on the files exactly as the repository delivers them, unpacked. For the other 67, no header, image or
other experimental value was changed, but the input was prepared by hand:

| | datasets |
|---|---|
| images stored as single compressed files, decompressed first | 46 |
| another sweep or master file chosen than the rule takes | 14 |
| one pass taken out of a series of files that holds two | 4 |
| series cut at images with a wrong wavelength in their header | 1 |
| data files given the names their master file expects | 2 |

No images were left out because of radiation damage or poor data. In the 5 datasets where only part of the images is
used, `rugnux` had refused the series as deposited, so none had been processed before the cut.

For 63 datasets no PDB entry was found automatically, and it was assigned by hand. Nearly all of this was done
after a first run of these datasets, by the instance that runs the collection; none of it reached
development.

## Datasets

Each PDB entry links to its RCSB page and is listed with two DOIs:

- the entry's own deposition DOI;
- the DOI of the publication cited as the entry's primary citation, where the entry has one.

Entries whose primary citation is still "To be published" have no publication DOI.

Every DOI was resolved through doi.org before it was written here:

- each deposition DOI leads to the wwPDB page of its own entry;
- the title registered for each publication DOI matches the title of the entry's primary citation.

| PDB | Deposition DOI | Publication DOI |
|---|---|---|
| [10AF](https://www.rcsb.org/structure/10AF) | [10.2210/pdb10af/pdb](https://doi.org/10.2210/pdb10af/pdb) |  |
| [10BL](https://www.rcsb.org/structure/10BL) | [10.2210/pdb10bl/pdb](https://doi.org/10.2210/pdb10bl/pdb) |  |
| [10BM](https://www.rcsb.org/structure/10BM) | [10.2210/pdb10bm/pdb](https://doi.org/10.2210/pdb10bm/pdb) |  |
| [10JU](https://www.rcsb.org/structure/10JU) | [10.2210/pdb10ju/pdb](https://doi.org/10.2210/pdb10ju/pdb) |  |
| [10KE](https://www.rcsb.org/structure/10KE) | [10.2210/pdb10ke/pdb](https://doi.org/10.2210/pdb10ke/pdb) |  |
| [10NH](https://www.rcsb.org/structure/10NH) | [10.2210/pdb10nh/pdb](https://doi.org/10.2210/pdb10nh/pdb) |  |
| [10SL](https://www.rcsb.org/structure/10SL) | [10.2210/pdb10sl/pdb](https://doi.org/10.2210/pdb10sl/pdb) |  |
| [10SR](https://www.rcsb.org/structure/10SR) | [10.2210/pdb10sr/pdb](https://doi.org/10.2210/pdb10sr/pdb) |  |
| [10SW](https://www.rcsb.org/structure/10SW) | [10.2210/pdb10sw/pdb](https://doi.org/10.2210/pdb10sw/pdb) |  |
| [10UH](https://www.rcsb.org/structure/10UH) | [10.2210/pdb10uh/pdb](https://doi.org/10.2210/pdb10uh/pdb) |  |
| [10UI](https://www.rcsb.org/structure/10UI) | [10.2210/pdb10ui/pdb](https://doi.org/10.2210/pdb10ui/pdb) |  |
| [10YY](https://www.rcsb.org/structure/10YY) | [10.2210/pdb10yy/pdb](https://doi.org/10.2210/pdb10yy/pdb) |  |
| [11BL](https://www.rcsb.org/structure/11BL) | [10.2210/pdb11bl/pdb](https://doi.org/10.2210/pdb11bl/pdb) |  |
| [11EF](https://www.rcsb.org/structure/11EF) | [10.2210/pdb11ef/pdb](https://doi.org/10.2210/pdb11ef/pdb) |  |
| [11EG](https://www.rcsb.org/structure/11EG) | [10.2210/pdb11eg/pdb](https://doi.org/10.2210/pdb11eg/pdb) |  |
| [11HY](https://www.rcsb.org/structure/11HY) | [10.2210/pdb11hy/pdb](https://doi.org/10.2210/pdb11hy/pdb) |  |
| [11TE](https://www.rcsb.org/structure/11TE) | [10.2210/pdb11te/pdb](https://doi.org/10.2210/pdb11te/pdb) |  |
| [11WX](https://www.rcsb.org/structure/11WX) | [10.2210/pdb11wx/pdb](https://doi.org/10.2210/pdb11wx/pdb) |  |
| [12IS](https://www.rcsb.org/structure/12IS) | [10.2210/pdb12is/pdb](https://doi.org/10.2210/pdb12is/pdb) |  |
| [12OB](https://www.rcsb.org/structure/12OB) | [10.2210/pdb12ob/pdb](https://doi.org/10.2210/pdb12ob/pdb) |  |
| [12OC](https://www.rcsb.org/structure/12OC) | [10.2210/pdb12oc/pdb](https://doi.org/10.2210/pdb12oc/pdb) |  |
| [12PL](https://www.rcsb.org/structure/12PL) | [10.2210/pdb12pl/pdb](https://doi.org/10.2210/pdb12pl/pdb) |  |
| [12SS](https://www.rcsb.org/structure/12SS) | [10.2210/pdb12ss/pdb](https://doi.org/10.2210/pdb12ss/pdb) |  |
| [13CZ](https://www.rcsb.org/structure/13CZ) | [10.2210/pdb13cz/pdb](https://doi.org/10.2210/pdb13cz/pdb) |  |
| [13DZ](https://www.rcsb.org/structure/13DZ) | [10.2210/pdb13dz/pdb](https://doi.org/10.2210/pdb13dz/pdb) | [10.1021/acs.jmedchem.6c01466](https://doi.org/10.1021/acs.jmedchem.6c01466) |
| [13EA](https://www.rcsb.org/structure/13EA) | [10.2210/pdb13ea/pdb](https://doi.org/10.2210/pdb13ea/pdb) | [10.1021/acs.jmedchem.6c01466](https://doi.org/10.1021/acs.jmedchem.6c01466) |
| [13EB](https://www.rcsb.org/structure/13EB) | [10.2210/pdb13eb/pdb](https://doi.org/10.2210/pdb13eb/pdb) | [10.1021/acs.jmedchem.6c01466](https://doi.org/10.1021/acs.jmedchem.6c01466) |
| [13EE](https://www.rcsb.org/structure/13EE) | [10.2210/pdb13ee/pdb](https://doi.org/10.2210/pdb13ee/pdb) |  |
| [13EW](https://www.rcsb.org/structure/13EW) | [10.2210/pdb13ew/pdb](https://doi.org/10.2210/pdb13ew/pdb) |  |
| [13FC](https://www.rcsb.org/structure/13FC) | [10.2210/pdb13fc/pdb](https://doi.org/10.2210/pdb13fc/pdb) |  |
| [13FV](https://www.rcsb.org/structure/13FV) | [10.2210/pdb13fv/pdb](https://doi.org/10.2210/pdb13fv/pdb) | [10.1063/4.0001217](https://doi.org/10.1063/4.0001217) |
| [13FW](https://www.rcsb.org/structure/13FW) | [10.2210/pdb13fw/pdb](https://doi.org/10.2210/pdb13fw/pdb) | [10.1063/4.0001217](https://doi.org/10.1063/4.0001217) |
| [13FX](https://www.rcsb.org/structure/13FX) | [10.2210/pdb13fx/pdb](https://doi.org/10.2210/pdb13fx/pdb) | [10.1063/4.0001217](https://doi.org/10.1063/4.0001217) |
| [13GN](https://www.rcsb.org/structure/13GN) | [10.2210/pdb13gn/pdb](https://doi.org/10.2210/pdb13gn/pdb) |  |
| [13HN](https://www.rcsb.org/structure/13HN) | [10.2210/pdb13hn/pdb](https://doi.org/10.2210/pdb13hn/pdb) | [10.1063/4.0001217](https://doi.org/10.1063/4.0001217) |
| [13JB](https://www.rcsb.org/structure/13JB) | [10.2210/pdb13jb/pdb](https://doi.org/10.2210/pdb13jb/pdb) |  |
| [13JM](https://www.rcsb.org/structure/13JM) | [10.2210/pdb13jm/pdb](https://doi.org/10.2210/pdb13jm/pdb) |  |
| [1O1X](https://www.rcsb.org/structure/1O1X) | [10.2210/pdb1o1x/pdb](https://doi.org/10.2210/pdb1o1x/pdb) | [10.1002/prot.20129](https://doi.org/10.1002/prot.20129) |
| [1O22](https://www.rcsb.org/structure/1O22) | [10.2210/pdb1o22/pdb](https://doi.org/10.2210/pdb1o22/pdb) | [10.1002/prot.20138](https://doi.org/10.1002/prot.20138) |
| [1O5K](https://www.rcsb.org/structure/1O5K) | [10.2210/pdb1o5k/pdb](https://doi.org/10.2210/pdb1o5k/pdb) |  |
| [1U9C](https://www.rcsb.org/structure/1U9C) | [10.2210/pdb1u9c/pdb](https://doi.org/10.2210/pdb1u9c/pdb) |  |
| [1VJO](https://www.rcsb.org/structure/1VJO) | [10.2210/pdb1vjo/pdb](https://doi.org/10.2210/pdb1vjo/pdb) | [10.1002/prot.20360](https://doi.org/10.1002/prot.20360) |
| [1VKH](https://www.rcsb.org/structure/1VKH) | [10.2210/pdb1vkh/pdb](https://doi.org/10.2210/pdb1vkh/pdb) | [10.1002/prot.20336](https://doi.org/10.1002/prot.20336) |
| [1VKY](https://www.rcsb.org/structure/1VKY) | [10.2210/pdb1vky/pdb](https://doi.org/10.2210/pdb1vky/pdb) | [10.1002/prot.20419](https://doi.org/10.1002/prot.20419) |
| [1VP2](https://www.rcsb.org/structure/1VP2) | [10.2210/pdb1vp2/pdb](https://doi.org/10.2210/pdb1vp2/pdb) |  |
| [1VPA](https://www.rcsb.org/structure/1VPA) | [10.2210/pdb1vpa/pdb](https://doi.org/10.2210/pdb1vpa/pdb) |  |
| [1VPX](https://www.rcsb.org/structure/1VPX) | [10.2210/pdb1vpx/pdb](https://doi.org/10.2210/pdb1vpx/pdb) |  |
| [1VQR](https://www.rcsb.org/structure/1VQR) | [10.2210/pdb1vqr/pdb](https://doi.org/10.2210/pdb1vqr/pdb) | [10.1002/prot.20611](https://doi.org/10.1002/prot.20611) |
| [1VQU](https://www.rcsb.org/structure/1VQU) | [10.2210/pdb1vqu/pdb](https://doi.org/10.2210/pdb1vqu/pdb) |  |
| [1VR3](https://www.rcsb.org/structure/1VR3) | [10.2210/pdb1vr3/pdb](https://doi.org/10.2210/pdb1vr3/pdb) | [10.1002/prot.20947](https://doi.org/10.1002/prot.20947) |
| [1VR5](https://www.rcsb.org/structure/1VR5) | [10.2210/pdb1vr5/pdb](https://doi.org/10.2210/pdb1vr5/pdb) |  |
| [1VR7](https://www.rcsb.org/structure/1VR7) | [10.2210/pdb1vr7/pdb](https://doi.org/10.2210/pdb1vr7/pdb) |  |
| [1VR9](https://www.rcsb.org/structure/1VR9) | [10.2210/pdb1vr9/pdb](https://doi.org/10.2210/pdb1vr9/pdb) |  |
| [1VRG](https://www.rcsb.org/structure/1VRG) | [10.2210/pdb1vrg/pdb](https://doi.org/10.2210/pdb1vrg/pdb) |  |
| [1WQ6](https://www.rcsb.org/structure/1WQ6) | [10.2210/pdb1wq6/pdb](https://doi.org/10.2210/pdb1wq6/pdb) | [10.1016/j.ccr.2006.03.012](https://doi.org/10.1016/j.ccr.2006.03.012) |
| [1YQ2](https://www.rcsb.org/structure/1YQ2) | [10.2210/pdb1yq2/pdb](https://doi.org/10.2210/pdb1yq2/pdb) | [10.1016/j.jmb.2005.08.028](https://doi.org/10.1016/j.jmb.2005.08.028) |
| [1ZLF](https://www.rcsb.org/structure/1ZLF) | [10.2210/pdb1zlf/pdb](https://doi.org/10.2210/pdb1zlf/pdb) | [10.1021/jm0605583](https://doi.org/10.1021/jm0605583) |
| [21OK](https://www.rcsb.org/structure/21OK) | [10.2210/pdb21ok/pdb](https://doi.org/10.2210/pdb21ok/pdb) | [10.1111/febs.70476](https://doi.org/10.1111/febs.70476) |
| [21OM](https://www.rcsb.org/structure/21OM) | [10.2210/pdb21om/pdb](https://doi.org/10.2210/pdb21om/pdb) | [10.1111/febs.70476](https://doi.org/10.1111/febs.70476) |
| [21OO](https://www.rcsb.org/structure/21OO) | [10.2210/pdb21oo/pdb](https://doi.org/10.2210/pdb21oo/pdb) | [10.1111/febs.70476](https://doi.org/10.1111/febs.70476) |
| [22LX](https://www.rcsb.org/structure/22LX) | [10.2210/pdb22lx/pdb](https://doi.org/10.2210/pdb22lx/pdb) | [10.1002/prot.70162](https://doi.org/10.1002/prot.70162) |
| [24IR](https://www.rcsb.org/structure/24IR) | [10.2210/pdb24ir/pdb](https://doi.org/10.2210/pdb24ir/pdb) | [10.1016/j.jbc.2026.113530](https://doi.org/10.1016/j.jbc.2026.113530) |
| [26UI](https://www.rcsb.org/structure/26UI) | [10.2210/pdb26ui/pdb](https://doi.org/10.2210/pdb26ui/pdb) |  |
| [28NP](https://www.rcsb.org/structure/28NP) | [10.2210/pdb28np/pdb](https://doi.org/10.2210/pdb28np/pdb) |  |
| [29HN](https://www.rcsb.org/structure/29HN) | [10.2210/pdb29hn/pdb](https://doi.org/10.2210/pdb29hn/pdb) |  |
| [29WJ](https://www.rcsb.org/structure/29WJ) | [10.2210/pdb29wj/pdb](https://doi.org/10.2210/pdb29wj/pdb) | [10.1016/j.ijbiomac.2026.154499](https://doi.org/10.1016/j.ijbiomac.2026.154499) |
| [2AFB](https://www.rcsb.org/structure/2AFB) | [10.2210/pdb2afb/pdb](https://doi.org/10.2210/pdb2afb/pdb) | [10.1002/prot.21842](https://doi.org/10.1002/prot.21842) |
| [2B33](https://www.rcsb.org/structure/2B33) | [10.2210/pdb2b33/pdb](https://doi.org/10.2210/pdb2b33/pdb) |  |
| [2ESS](https://www.rcsb.org/structure/2ESS) | [10.2210/pdb2ess/pdb](https://doi.org/10.2210/pdb2ess/pdb) |  |
| [2ETD](https://www.rcsb.org/structure/2ETD) | [10.2210/pdb2etd/pdb](https://doi.org/10.2210/pdb2etd/pdb) |  |
| [2F8J](https://www.rcsb.org/structure/2F8J) | [10.2210/pdb2f8j/pdb](https://doi.org/10.2210/pdb2f8j/pdb) |  |
| [2FG9](https://www.rcsb.org/structure/2FG9) | [10.2210/pdb2fg9/pdb](https://doi.org/10.2210/pdb2fg9/pdb) |  |
| [2FM1](https://www.rcsb.org/structure/2FM1) | [10.2210/pdb2fm1/pdb](https://doi.org/10.2210/pdb2fm1/pdb) |  |
| [2FNO](https://www.rcsb.org/structure/2FNO) | [10.2210/pdb2fno/pdb](https://doi.org/10.2210/pdb2fno/pdb) | [10.1002/prot.21130](https://doi.org/10.1002/prot.21130) |
| [2FYX](https://www.rcsb.org/structure/2FYX) | [10.2210/pdb2fyx/pdb](https://doi.org/10.2210/pdb2fyx/pdb) |  |
| [2G42](https://www.rcsb.org/structure/2G42) | [10.2210/pdb2g42/pdb](https://doi.org/10.2210/pdb2g42/pdb) |  |
| [2GRJ](https://www.rcsb.org/structure/2GRJ) | [10.2210/pdb2grj/pdb](https://doi.org/10.2210/pdb2grj/pdb) |  |
| [2H0V](https://www.rcsb.org/structure/2H0V) | [10.2210/pdb2h0v/pdb](https://doi.org/10.2210/pdb2h0v/pdb) |  |
| [2HLZ](https://www.rcsb.org/structure/2HLZ) | [10.2210/pdb2hlz/pdb](https://doi.org/10.2210/pdb2hlz/pdb) | [10.1016/j.jbc.2024.107538](https://doi.org/10.1016/j.jbc.2024.107538) |
| [2HR2](https://www.rcsb.org/structure/2HR2) | [10.2210/pdb2hr2/pdb](https://doi.org/10.2210/pdb2hr2/pdb) |  |
| [2IAY](https://www.rcsb.org/structure/2IAY) | [10.2210/pdb2iay/pdb](https://doi.org/10.2210/pdb2iay/pdb) | [10.1107/S1744309109023689](https://doi.org/10.1107/S1744309109023689) |
| [2O7T](https://www.rcsb.org/structure/2O7T) | [10.2210/pdb2o7t/pdb](https://doi.org/10.2210/pdb2o7t/pdb) |  |
| [2OIK](https://www.rcsb.org/structure/2OIK) | [10.2210/pdb2oik/pdb](https://doi.org/10.2210/pdb2oik/pdb) |  |
| [2OWP](https://www.rcsb.org/structure/2OWP) | [10.2210/pdb2owp/pdb](https://doi.org/10.2210/pdb2owp/pdb) |  |
| [2P97](https://www.rcsb.org/structure/2P97) | [10.2210/pdb2p97/pdb](https://doi.org/10.2210/pdb2p97/pdb) |  |
| [2PC6](https://www.rcsb.org/structure/2PC6) | [10.2210/pdb2pc6/pdb](https://doi.org/10.2210/pdb2pc6/pdb) | [10.1110/ps.072793807](https://doi.org/10.1110/ps.072793807) |
| [2QFZ](https://www.rcsb.org/structure/2QFZ) | [10.2210/pdb2qfz/pdb](https://doi.org/10.2210/pdb2qfz/pdb) |  |
| [2QMQ](https://www.rcsb.org/structure/2QMQ) | [10.2210/pdb2qmq/pdb](https://doi.org/10.2210/pdb2qmq/pdb) | [10.1074/jbc.M110.170803](https://doi.org/10.1074/jbc.M110.170803) |
| [2QQ8](https://www.rcsb.org/structure/2QQ8) | [10.2210/pdb2qq8/pdb](https://doi.org/10.2210/pdb2qq8/pdb) |  |
| [2QSY](https://www.rcsb.org/structure/2QSY) | [10.2210/pdb2qsy/pdb](https://doi.org/10.2210/pdb2qsy/pdb) | [10.1371/journal.pbio.0050263](https://doi.org/10.1371/journal.pbio.0050263) |
| [2QT1](https://www.rcsb.org/structure/2QT1) | [10.2210/pdb2qt1/pdb](https://doi.org/10.2210/pdb2qt1/pdb) | [10.1371/journal.pbio.0050263](https://doi.org/10.1371/journal.pbio.0050263) |
| [2QZC](https://www.rcsb.org/structure/2QZC) | [10.2210/pdb2qzc/pdb](https://doi.org/10.2210/pdb2qzc/pdb) |  |
| [2R3B](https://www.rcsb.org/structure/2R3B) | [10.2210/pdb2r3b/pdb](https://doi.org/10.2210/pdb2r3b/pdb) |  |
| [2RHM](https://www.rcsb.org/structure/2RHM) | [10.2210/pdb2rhm/pdb](https://doi.org/10.2210/pdb2rhm/pdb) |  |
| [30DA](https://www.rcsb.org/structure/30DA) | [10.2210/pdb30da/pdb](https://doi.org/10.2210/pdb30da/pdb) | [10.1107/S1600576726007880](https://doi.org/10.1107/S1600576726007880) |
| [30DB](https://www.rcsb.org/structure/30DB) | [10.2210/pdb30db/pdb](https://doi.org/10.2210/pdb30db/pdb) | [10.1107/S1600576726007880](https://doi.org/10.1107/S1600576726007880) |
| [30OU](https://www.rcsb.org/structure/30OU) | [10.2210/pdb30ou/pdb](https://doi.org/10.2210/pdb30ou/pdb) |  |
| [30OV](https://www.rcsb.org/structure/30OV) | [10.2210/pdb30ov/pdb](https://doi.org/10.2210/pdb30ov/pdb) |  |
| [30OW](https://www.rcsb.org/structure/30OW) | [10.2210/pdb30ow/pdb](https://doi.org/10.2210/pdb30ow/pdb) |  |
| [30OX](https://www.rcsb.org/structure/30OX) | [10.2210/pdb30ox/pdb](https://doi.org/10.2210/pdb30ox/pdb) |  |
| [30OY](https://www.rcsb.org/structure/30OY) | [10.2210/pdb30oy/pdb](https://doi.org/10.2210/pdb30oy/pdb) |  |
| [30OZ](https://www.rcsb.org/structure/30OZ) | [10.2210/pdb30oz/pdb](https://doi.org/10.2210/pdb30oz/pdb) |  |
| [30PA](https://www.rcsb.org/structure/30PA) | [10.2210/pdb30pa/pdb](https://doi.org/10.2210/pdb30pa/pdb) |  |
| [30PB](https://www.rcsb.org/structure/30PB) | [10.2210/pdb30pb/pdb](https://doi.org/10.2210/pdb30pb/pdb) |  |
| [34FS](https://www.rcsb.org/structure/34FS) | [10.2210/pdb34fs/pdb](https://doi.org/10.2210/pdb34fs/pdb) | [10.1107/S2059798326010624](https://doi.org/10.1107/S2059798326010624) |
| [35SB](https://www.rcsb.org/structure/35SB) | [10.2210/pdb35sb/pdb](https://doi.org/10.2210/pdb35sb/pdb) |  |
| [35SL](https://www.rcsb.org/structure/35SL) | [10.2210/pdb35sl/pdb](https://doi.org/10.2210/pdb35sl/pdb) |  |
| [35YG](https://www.rcsb.org/structure/35YG) | [10.2210/pdb35yg/pdb](https://doi.org/10.2210/pdb35yg/pdb) |  |
| [36IQ](https://www.rcsb.org/structure/36IQ) | [10.2210/pdb36iq/pdb](https://doi.org/10.2210/pdb36iq/pdb) |  |
| [36IW](https://www.rcsb.org/structure/36IW) | [10.2210/pdb36iw/pdb](https://doi.org/10.2210/pdb36iw/pdb) |  |
| [36LW](https://www.rcsb.org/structure/36LW) | [10.2210/pdb36lw/pdb](https://doi.org/10.2210/pdb36lw/pdb) |  |
| [36NQ](https://www.rcsb.org/structure/36NQ) | [10.2210/pdb36nq/pdb](https://doi.org/10.2210/pdb36nq/pdb) |  |
| [36OT](https://www.rcsb.org/structure/36OT) | [10.2210/pdb36ot/pdb](https://doi.org/10.2210/pdb36ot/pdb) |  |
| [36OW](https://www.rcsb.org/structure/36OW) | [10.2210/pdb36ow/pdb](https://doi.org/10.2210/pdb36ow/pdb) |  |
| [36ZF](https://www.rcsb.org/structure/36ZF) | [10.2210/pdb36zf/pdb](https://doi.org/10.2210/pdb36zf/pdb) |  |
| [37AP](https://www.rcsb.org/structure/37AP) | [10.2210/pdb37ap/pdb](https://doi.org/10.2210/pdb37ap/pdb) |  |
| [37AS](https://www.rcsb.org/structure/37AS) | [10.2210/pdb37as/pdb](https://doi.org/10.2210/pdb37as/pdb) |  |
| [37BG](https://www.rcsb.org/structure/37BG) | [10.2210/pdb37bg/pdb](https://doi.org/10.2210/pdb37bg/pdb) |  |
| [37EL](https://www.rcsb.org/structure/37EL) | [10.2210/pdb37el/pdb](https://doi.org/10.2210/pdb37el/pdb) |  |
| [37EO](https://www.rcsb.org/structure/37EO) | [10.2210/pdb37eo/pdb](https://doi.org/10.2210/pdb37eo/pdb) |  |
| [37EP](https://www.rcsb.org/structure/37EP) | [10.2210/pdb37ep/pdb](https://doi.org/10.2210/pdb37ep/pdb) |  |
| [37ET](https://www.rcsb.org/structure/37ET) | [10.2210/pdb37et/pdb](https://doi.org/10.2210/pdb37et/pdb) |  |
| [37EU](https://www.rcsb.org/structure/37EU) | [10.2210/pdb37eu/pdb](https://doi.org/10.2210/pdb37eu/pdb) |  |
| [37FC](https://www.rcsb.org/structure/37FC) | [10.2210/pdb37fc/pdb](https://doi.org/10.2210/pdb37fc/pdb) |  |
| [37OP](https://www.rcsb.org/structure/37OP) | [10.2210/pdb37op/pdb](https://doi.org/10.2210/pdb37op/pdb) |  |
| [38EL](https://www.rcsb.org/structure/38EL) | [10.2210/pdb38el/pdb](https://doi.org/10.2210/pdb38el/pdb) |  |
| [38EP](https://www.rcsb.org/structure/38EP) | [10.2210/pdb38ep/pdb](https://doi.org/10.2210/pdb38ep/pdb) |  |
| [38EW](https://www.rcsb.org/structure/38EW) | [10.2210/pdb38ew/pdb](https://doi.org/10.2210/pdb38ew/pdb) |  |
| [38EX](https://www.rcsb.org/structure/38EX) | [10.2210/pdb38ex/pdb](https://doi.org/10.2210/pdb38ex/pdb) |  |
| [38EY](https://www.rcsb.org/structure/38EY) | [10.2210/pdb38ey/pdb](https://doi.org/10.2210/pdb38ey/pdb) |  |
| [38KC](https://www.rcsb.org/structure/38KC) | [10.2210/pdb38kc/pdb](https://doi.org/10.2210/pdb38kc/pdb) |  |
| [38LE](https://www.rcsb.org/structure/38LE) | [10.2210/pdb38le/pdb](https://doi.org/10.2210/pdb38le/pdb) |  |
| [38LI](https://www.rcsb.org/structure/38LI) | [10.2210/pdb38li/pdb](https://doi.org/10.2210/pdb38li/pdb) |  |
| [38LJ](https://www.rcsb.org/structure/38LJ) | [10.2210/pdb38lj/pdb](https://doi.org/10.2210/pdb38lj/pdb) |  |
| [38LL](https://www.rcsb.org/structure/38LL) | [10.2210/pdb38ll/pdb](https://doi.org/10.2210/pdb38ll/pdb) |  |
| [38MD](https://www.rcsb.org/structure/38MD) | [10.2210/pdb38md/pdb](https://doi.org/10.2210/pdb38md/pdb) |  |
| [38OD](https://www.rcsb.org/structure/38OD) | [10.2210/pdb38od/pdb](https://doi.org/10.2210/pdb38od/pdb) |  |
| [38XX](https://www.rcsb.org/structure/38XX) | [10.2210/pdb38xx/pdb](https://doi.org/10.2210/pdb38xx/pdb) |  |
| [38XY](https://www.rcsb.org/structure/38XY) | [10.2210/pdb38xy/pdb](https://doi.org/10.2210/pdb38xy/pdb) |  |
| [38YC](https://www.rcsb.org/structure/38YC) | [10.2210/pdb38yc/pdb](https://doi.org/10.2210/pdb38yc/pdb) |  |
| [38YE](https://www.rcsb.org/structure/38YE) | [10.2210/pdb38ye/pdb](https://doi.org/10.2210/pdb38ye/pdb) |  |
| [38YL](https://www.rcsb.org/structure/38YL) | [10.2210/pdb38yl/pdb](https://doi.org/10.2210/pdb38yl/pdb) |  |
| [38YV](https://www.rcsb.org/structure/38YV) | [10.2210/pdb38yv/pdb](https://doi.org/10.2210/pdb38yv/pdb) |  |
| [38YW](https://www.rcsb.org/structure/38YW) | [10.2210/pdb38yw/pdb](https://doi.org/10.2210/pdb38yw/pdb) |  |
| [38YX](https://www.rcsb.org/structure/38YX) | [10.2210/pdb38yx/pdb](https://doi.org/10.2210/pdb38yx/pdb) |  |
| [38YY](https://www.rcsb.org/structure/38YY) | [10.2210/pdb38yy/pdb](https://doi.org/10.2210/pdb38yy/pdb) |  |
| [38ZS](https://www.rcsb.org/structure/38ZS) | [10.2210/pdb38zs/pdb](https://doi.org/10.2210/pdb38zs/pdb) |  |
| [39AC](https://www.rcsb.org/structure/39AC) | [10.2210/pdb39ac/pdb](https://doi.org/10.2210/pdb39ac/pdb) |  |
| [39PB](https://www.rcsb.org/structure/39PB) | [10.2210/pdb39pb/pdb](https://doi.org/10.2210/pdb39pb/pdb) |  |
| [39PC](https://www.rcsb.org/structure/39PC) | [10.2210/pdb39pc/pdb](https://doi.org/10.2210/pdb39pc/pdb) |  |
| [39PE](https://www.rcsb.org/structure/39PE) | [10.2210/pdb39pe/pdb](https://doi.org/10.2210/pdb39pe/pdb) |  |
| [39PS](https://www.rcsb.org/structure/39PS) | [10.2210/pdb39ps/pdb](https://doi.org/10.2210/pdb39ps/pdb) |  |
| [39QY](https://www.rcsb.org/structure/39QY) | [10.2210/pdb39qy/pdb](https://doi.org/10.2210/pdb39qy/pdb) |  |
| [39RG](https://www.rcsb.org/structure/39RG) | [10.2210/pdb39rg/pdb](https://doi.org/10.2210/pdb39rg/pdb) |  |
| [39RI](https://www.rcsb.org/structure/39RI) | [10.2210/pdb39ri/pdb](https://doi.org/10.2210/pdb39ri/pdb) |  |
| [3C8V](https://www.rcsb.org/structure/3C8V) | [10.2210/pdb3c8v/pdb](https://doi.org/10.2210/pdb3c8v/pdb) |  |
| [3CJM](https://www.rcsb.org/structure/3CJM) | [10.2210/pdb3cjm/pdb](https://doi.org/10.2210/pdb3cjm/pdb) |  |
| [3DZV](https://www.rcsb.org/structure/3DZV) | [10.2210/pdb3dzv/pdb](https://doi.org/10.2210/pdb3dzv/pdb) |  |
| [3E4V](https://www.rcsb.org/structure/3E4V) | [10.2210/pdb3e4v/pdb](https://doi.org/10.2210/pdb3e4v/pdb) |  |
| [3FEZ](https://www.rcsb.org/structure/3FEZ) | [10.2210/pdb3fez/pdb](https://doi.org/10.2210/pdb3fez/pdb) |  |
| [3FMB](https://www.rcsb.org/structure/3FMB) | [10.2210/pdb3fmb/pdb](https://doi.org/10.2210/pdb3fmb/pdb) |  |
| [3FS2](https://www.rcsb.org/structure/3FS2) | [10.2210/pdb3fs2/pdb](https://doi.org/10.2210/pdb3fs2/pdb) |  |
| [3G48](https://www.rcsb.org/structure/3G48) | [10.2210/pdb3g48/pdb](https://doi.org/10.2210/pdb3g48/pdb) |  |
| [3G68](https://www.rcsb.org/structure/3G68) | [10.2210/pdb3g68/pdb](https://doi.org/10.2210/pdb3g68/pdb) |  |
| [3GMT](https://www.rcsb.org/structure/3GMT) | [10.2210/pdb3gmt/pdb](https://doi.org/10.2210/pdb3gmt/pdb) | [10.1016/j.bbrc.2010.03.112](https://doi.org/10.1016/j.bbrc.2010.03.112) |
| [3GSE](https://www.rcsb.org/structure/3GSE) | [10.2210/pdb3gse/pdb](https://doi.org/10.2210/pdb3gse/pdb) |  |
| [3GVG](https://www.rcsb.org/structure/3GVG) | [10.2210/pdb3gvg/pdb](https://doi.org/10.2210/pdb3gvg/pdb) | [10.1016/j.tube.2014.12.003](https://doi.org/10.1016/j.tube.2014.12.003) |
| [3GZR](https://www.rcsb.org/structure/3GZR) | [10.2210/pdb3gzr/pdb](https://doi.org/10.2210/pdb3gzr/pdb) |  |
| [3H3I](https://www.rcsb.org/structure/3H3I) | [10.2210/pdb3h3i/pdb](https://doi.org/10.2210/pdb3h3i/pdb) |  |
| [3H50](https://www.rcsb.org/structure/3H50) | [10.2210/pdb3h50/pdb](https://doi.org/10.2210/pdb3h50/pdb) | [10.1107/S1744309109021988](https://doi.org/10.1107/S1744309109021988) |
| [3HJJ](https://www.rcsb.org/structure/3HJJ) | [10.2210/pdb3hjj/pdb](https://doi.org/10.2210/pdb3hjj/pdb) |  |
| [3HMQ](https://www.rcsb.org/structure/3HMQ) | [10.2210/pdb3hmq/pdb](https://doi.org/10.2210/pdb3hmq/pdb) |  |
| [3HRP](https://www.rcsb.org/structure/3HRP) | [10.2210/pdb3hrp/pdb](https://doi.org/10.2210/pdb3hrp/pdb) |  |
| [3I1I](https://www.rcsb.org/structure/3I1I) | [10.2210/pdb3i1i/pdb](https://doi.org/10.2210/pdb3i1i/pdb) |  |
| [3IIE](https://www.rcsb.org/structure/3IIE) | [10.2210/pdb3iie/pdb](https://doi.org/10.2210/pdb3iie/pdb) |  |
| [3INN](https://www.rcsb.org/structure/3INN) | [10.2210/pdb3inn/pdb](https://doi.org/10.2210/pdb3inn/pdb) |  |
| [3IST](https://www.rcsb.org/structure/3IST) | [10.2210/pdb3ist/pdb](https://doi.org/10.2210/pdb3ist/pdb) |  |
| [3ISV](https://www.rcsb.org/structure/3ISV) | [10.2210/pdb3isv/pdb](https://doi.org/10.2210/pdb3isv/pdb) |  |
| [3K9W](https://www.rcsb.org/structure/3K9W) | [10.2210/pdb3k9w/pdb](https://doi.org/10.2210/pdb3k9w/pdb) | [10.1107/S1744309111004349](https://doi.org/10.1107/S1744309111004349) |
| [3KH1](https://www.rcsb.org/structure/3KH1) | [10.2210/pdb3kh1/pdb](https://doi.org/10.2210/pdb3kh1/pdb) |  |
| [3KZL](https://www.rcsb.org/structure/3KZL) | [10.2210/pdb3kzl/pdb](https://doi.org/10.2210/pdb3kzl/pdb) | [10.1016/j.jmb.2011.04.076](https://doi.org/10.1016/j.jmb.2011.04.076) |
| [3LV0](https://www.rcsb.org/structure/3LV0) | [10.2210/pdb3lv0/pdb](https://doi.org/10.2210/pdb3lv0/pdb) |  |
| [3LXY](https://www.rcsb.org/structure/3LXY) | [10.2210/pdb3lxy/pdb](https://doi.org/10.2210/pdb3lxy/pdb) |  |
| [3M5P](https://www.rcsb.org/structure/3M5P) | [10.2210/pdb3m5p/pdb](https://doi.org/10.2210/pdb3m5p/pdb) |  |
| [3M5U](https://www.rcsb.org/structure/3M5U) | [10.2210/pdb3m5u/pdb](https://doi.org/10.2210/pdb3m5u/pdb) |  |
| [3M6L](https://www.rcsb.org/structure/3M6L) | [10.2210/pdb3m6l/pdb](https://doi.org/10.2210/pdb3m6l/pdb) |  |
| [3MBD](https://www.rcsb.org/structure/3MBD) | [10.2210/pdb3mbd/pdb](https://doi.org/10.2210/pdb3mbd/pdb) | [10.1107/S1744309111021841](https://doi.org/10.1107/S1744309111021841) |
| [3MDP](https://www.rcsb.org/structure/3MDP) | [10.2210/pdb3mdp/pdb](https://doi.org/10.2210/pdb3mdp/pdb) |  |
| [3MMT](https://www.rcsb.org/structure/3MMT) | [10.2210/pdb3mmt/pdb](https://doi.org/10.2210/pdb3mmt/pdb) | [10.1107/S174430911101894X](https://doi.org/10.1107/S174430911101894X) |
| [3MQD](https://www.rcsb.org/structure/3MQD) | [10.2210/pdb3mqd/pdb](https://doi.org/10.2210/pdb3mqd/pdb) | [10.1002/prot.25765](https://doi.org/10.1002/prot.25765) |
| [3N0M](https://www.rcsb.org/structure/3N0M) | [10.2210/pdb3n0m/pdb](https://doi.org/10.2210/pdb3n0m/pdb) | [10.1016/j.jmb.2011.04.076](https://doi.org/10.1016/j.jmb.2011.04.076) |
| [3N4K](https://www.rcsb.org/structure/3N4K) | [10.2210/pdb3n4k/pdb](https://doi.org/10.2210/pdb3n4k/pdb) |  |
| [3N6Y](https://www.rcsb.org/structure/3N6Y) | [10.2210/pdb3n6y/pdb](https://doi.org/10.2210/pdb3n6y/pdb) |  |
| [3NAV](https://www.rcsb.org/structure/3NAV) | [10.2210/pdb3nav/pdb](https://doi.org/10.2210/pdb3nav/pdb) |  |
| [3NQH](https://www.rcsb.org/structure/3NQH) | [10.2210/pdb3nqh/pdb](https://doi.org/10.2210/pdb3nqh/pdb) |  |
| [3O04](https://www.rcsb.org/structure/3O04) | [10.2210/pdb3o04/pdb](https://doi.org/10.2210/pdb3o04/pdb) |  |
| [3O38](https://www.rcsb.org/structure/3O38) | [10.2210/pdb3o38/pdb](https://doi.org/10.2210/pdb3o38/pdb) | [10.1016/j.tube.2014.12.003](https://doi.org/10.1016/j.tube.2014.12.003) |
| [3O6C](https://www.rcsb.org/structure/3O6C) | [10.2210/pdb3o6c/pdb](https://doi.org/10.2210/pdb3o6c/pdb) |  |
| [3OC6](https://www.rcsb.org/structure/3OC6) | [10.2210/pdb3oc6/pdb](https://doi.org/10.2210/pdb3oc6/pdb) | [10.1016/j.tube.2014.12.003](https://doi.org/10.1016/j.tube.2014.12.003) |
| [3OOW](https://www.rcsb.org/structure/3OOW) | [10.2210/pdb3oow/pdb](https://doi.org/10.2210/pdb3oow/pdb) |  |
| [3OP6](https://www.rcsb.org/structure/3OP6) | [10.2210/pdb3op6/pdb](https://doi.org/10.2210/pdb3op6/pdb) |  |
| [3OT1](https://www.rcsb.org/structure/3OT1) | [10.2210/pdb3ot1/pdb](https://doi.org/10.2210/pdb3ot1/pdb) |  |
| [3OUT](https://www.rcsb.org/structure/3OUT) | [10.2210/pdb3out/pdb](https://doi.org/10.2210/pdb3out/pdb) |  |
| [3P52](https://www.rcsb.org/structure/3P52) | [10.2210/pdb3p52/pdb](https://doi.org/10.2210/pdb3p52/pdb) |  |
| [3PGY](https://www.rcsb.org/structure/3PGY) | [10.2210/pdb3pgy/pdb](https://doi.org/10.2210/pdb3pgy/pdb) |  |
| [3QMN](https://www.rcsb.org/structure/3QMN) | [10.2210/pdb3qmn/pdb](https://doi.org/10.2210/pdb3qmn/pdb) | [10.1107/S0907444912029101](https://doi.org/10.1107/S0907444912029101) |
| [3QTY](https://www.rcsb.org/structure/3QTY) | [10.2210/pdb3qty/pdb](https://doi.org/10.2210/pdb3qty/pdb) |  |
| [3R5X](https://www.rcsb.org/structure/3R5X) | [10.2210/pdb3r5x/pdb](https://doi.org/10.2210/pdb3r5x/pdb) |  |
| [3R9P](https://www.rcsb.org/structure/3R9P) | [10.2210/pdb3r9p/pdb](https://doi.org/10.2210/pdb3r9p/pdb) | [10.1016/j.tube.2014.12.003](https://doi.org/10.1016/j.tube.2014.12.003) |
| [3R9T](https://www.rcsb.org/structure/3R9T) | [10.2210/pdb3r9t/pdb](https://doi.org/10.2210/pdb3r9t/pdb) | [10.1016/j.tube.2014.12.003](https://doi.org/10.1016/j.tube.2014.12.003) |
| [3RHT](https://www.rcsb.org/structure/3RHT) | [10.2210/pdb3rht/pdb](https://doi.org/10.2210/pdb3rht/pdb) |  |
| [3RKK](https://www.rcsb.org/structure/3RKK) | [10.2210/pdb3rkk/pdb](https://doi.org/10.2210/pdb3rkk/pdb) | [10.1371/journal.pone.0024621](https://doi.org/10.1371/journal.pone.0024621) |
| [3RPZ](https://www.rcsb.org/structure/3RPZ) | [10.2210/pdb3rpz/pdb](https://doi.org/10.2210/pdb3rpz/pdb) | [10.1016/j.str.2012.07.016](https://doi.org/10.1016/j.str.2012.07.016) |
| [3RQ8](https://www.rcsb.org/structure/3RQ8) | [10.2210/pdb3rq8/pdb](https://doi.org/10.2210/pdb3rq8/pdb) | [10.1016/j.str.2012.07.016](https://doi.org/10.1016/j.str.2012.07.016) |
| [3RRI](https://www.rcsb.org/structure/3RRI) | [10.2210/pdb3rri/pdb](https://doi.org/10.2210/pdb3rri/pdb) |  |
| [3RRP](https://www.rcsb.org/structure/3RRP) | [10.2210/pdb3rrp/pdb](https://doi.org/10.2210/pdb3rrp/pdb) | [10.1016/j.tube.2014.12.003](https://doi.org/10.1016/j.tube.2014.12.003) |
| [3SZ3](https://www.rcsb.org/structure/3SZ3) | [10.2210/pdb3sz3/pdb](https://doi.org/10.2210/pdb3sz3/pdb) |  |
| [3TL2](https://www.rcsb.org/structure/3TL2) | [10.2210/pdb3tl2/pdb](https://doi.org/10.2210/pdb3tl2/pdb) |  |
| [3TS0](https://www.rcsb.org/structure/3TS0) | [10.2210/pdb3ts0/pdb](https://doi.org/10.2210/pdb3ts0/pdb) | [10.1016/j.cell.2011.10.020](https://doi.org/10.1016/j.cell.2011.10.020) |
| [3TX1](https://www.rcsb.org/structure/3TX1) | [10.2210/pdb3tx1/pdb](https://doi.org/10.2210/pdb3tx1/pdb) |  |
| [3TX2](https://www.rcsb.org/structure/3TX2) | [10.2210/pdb3tx2/pdb](https://doi.org/10.2210/pdb3tx2/pdb) | [10.1016/j.tube.2014.12.003](https://doi.org/10.1016/j.tube.2014.12.003) |
| [3U09](https://www.rcsb.org/structure/3U09) | [10.2210/pdb3u09/pdb](https://doi.org/10.2210/pdb3u09/pdb) | [10.1128/JB.00360-15](https://doi.org/10.1128/JB.00360-15) |
| [3U0E](https://www.rcsb.org/structure/3U0E) | [10.2210/pdb3u0e/pdb](https://doi.org/10.2210/pdb3u0e/pdb) | [10.1002/prot.25765](https://doi.org/10.1002/prot.25765) |
| [3U27](https://www.rcsb.org/structure/3U27) | [10.2210/pdb3u27/pdb](https://doi.org/10.2210/pdb3u27/pdb) |  |
| [3U2E](https://www.rcsb.org/structure/3U2E) | [10.2210/pdb3u2e/pdb](https://doi.org/10.2210/pdb3u2e/pdb) |  |
| [3U8R](https://www.rcsb.org/structure/3U8R) | [10.2210/pdb3u8r/pdb](https://doi.org/10.2210/pdb3u8r/pdb) | [10.1371/journal.pone.0034354](https://doi.org/10.1371/journal.pone.0034354) |
| [3U9E](https://www.rcsb.org/structure/3U9E) | [10.2210/pdb3u9e/pdb](https://doi.org/10.2210/pdb3u9e/pdb) |  |
| [3UF8](https://www.rcsb.org/structure/3UF8) | [10.2210/pdb3uf8/pdb](https://doi.org/10.2210/pdb3uf8/pdb) | [10.1128/AAC.01875-13](https://doi.org/10.1128/AAC.01875-13) |
| [3UGS](https://www.rcsb.org/structure/3UGS) | [10.2210/pdb3ugs/pdb](https://doi.org/10.2210/pdb3ugs/pdb) |  |
| [3UPS](https://www.rcsb.org/structure/3UPS) | [10.2210/pdb3ups/pdb](https://doi.org/10.2210/pdb3ups/pdb) |  |
| [3V08](https://www.rcsb.org/structure/3V08) | [10.2210/pdb3v08/pdb](https://doi.org/10.2210/pdb3v08/pdb) | [10.1016/j.molimm.2012.05.011](https://doi.org/10.1016/j.molimm.2012.05.011) |
| [3ZXU](https://www.rcsb.org/structure/3ZXU) | [10.2210/pdb3zxu/pdb](https://doi.org/10.2210/pdb3zxu/pdb) | [10.1038/EMBOR.2012.1](https://doi.org/10.1038/EMBOR.2012.1) |
| [40GV](https://www.rcsb.org/structure/40GV) | [10.2210/pdb40gv/pdb](https://doi.org/10.2210/pdb40gv/pdb) |  |
| [4DCI](https://www.rcsb.org/structure/4DCI) | [10.2210/pdb4dci/pdb](https://doi.org/10.2210/pdb4dci/pdb) |  |
| [4DYU](https://www.rcsb.org/structure/4DYU) | [10.2210/pdb4dyu/pdb](https://doi.org/10.2210/pdb4dyu/pdb) |  |
| [4E5S](https://www.rcsb.org/structure/4E5S) | [10.2210/pdb4e5s/pdb](https://doi.org/10.2210/pdb4e5s/pdb) |  |
| [4ECD](https://www.rcsb.org/structure/4ECD) | [10.2210/pdb4ecd/pdb](https://doi.org/10.2210/pdb4ecd/pdb) |  |
| [4EED](https://www.rcsb.org/structure/4EED) | [10.2210/pdb4eed/pdb](https://doi.org/10.2210/pdb4eed/pdb) | [10.1073/pnas.1209018109](https://doi.org/10.1073/pnas.1209018109) |
| [4EXQ](https://www.rcsb.org/structure/4EXQ) | [10.2210/pdb4exq/pdb](https://doi.org/10.2210/pdb4exq/pdb) | [10.1371/journal.pone.0053851](https://doi.org/10.1371/journal.pone.0053851) |
| [4EYG](https://www.rcsb.org/structure/4EYG) | [10.2210/pdb4eyg/pdb](https://doi.org/10.2210/pdb4eyg/pdb) | [10.1016/j.jmb.2012.08.017](https://doi.org/10.1016/j.jmb.2012.08.017) |
| [4F40](https://www.rcsb.org/structure/4F40) | [10.2210/pdb4f40/pdb](https://doi.org/10.2210/pdb4f40/pdb) | [10.1107/S2053230X15006883](https://doi.org/10.1107/S2053230X15006883) |
| [4F4H](https://www.rcsb.org/structure/4F4H) | [10.2210/pdb4f4h/pdb](https://doi.org/10.2210/pdb4f4h/pdb) | [10.1371/journal.pone.0053851](https://doi.org/10.1371/journal.pone.0053851) |
| [4FB7](https://www.rcsb.org/structure/4FB7) | [10.2210/pdb4fb7/pdb](https://doi.org/10.2210/pdb4fb7/pdb) |  |
| [4FIG](https://www.rcsb.org/structure/4FIG) | [10.2210/pdb4fig/pdb](https://doi.org/10.2210/pdb4fig/pdb) | [10.1073/pnas.1214447109](https://doi.org/10.1073/pnas.1214447109) |
| [4FII](https://www.rcsb.org/structure/4FII) | [10.2210/pdb4fii/pdb](https://doi.org/10.2210/pdb4fii/pdb) | [10.1073/pnas.1214447109](https://doi.org/10.1073/pnas.1214447109) |
| [4FO4](https://www.rcsb.org/structure/4FO4) | [10.2210/pdb4fo4/pdb](https://doi.org/10.2210/pdb4fo4/pdb) |  |
| [4FS7](https://www.rcsb.org/structure/4FS7) | [10.2210/pdb4fs7/pdb](https://doi.org/10.2210/pdb4fs7/pdb) |  |
| [4GB7](https://www.rcsb.org/structure/4GB7) | [10.2210/pdb4gb7/pdb](https://doi.org/10.2210/pdb4gb7/pdb) |  |
| [4GHM](https://www.rcsb.org/structure/4GHM) | [10.2210/pdb4ghm/pdb](https://doi.org/10.2210/pdb4ghm/pdb) |  |
| [4GKH](https://www.rcsb.org/structure/4GKH) | [10.2210/pdb4gkh/pdb](https://doi.org/10.2210/pdb4gkh/pdb) | [10.1042/BJ20130317](https://doi.org/10.1042/BJ20130317) |
| [4GNV](https://www.rcsb.org/structure/4GNV) | [10.2210/pdb4gnv/pdb](https://doi.org/10.2210/pdb4gnv/pdb) |  |
| [4GYM](https://www.rcsb.org/structure/4GYM) | [10.2210/pdb4gym/pdb](https://doi.org/10.2210/pdb4gym/pdb) |  |
| [4GYQ](https://www.rcsb.org/structure/4GYQ) | [10.2210/pdb4gyq/pdb](https://doi.org/10.2210/pdb4gyq/pdb) |  |
| [4H41](https://www.rcsb.org/structure/4H41) | [10.2210/pdb4h41/pdb](https://doi.org/10.2210/pdb4h41/pdb) |  |
| [4HSP](https://www.rcsb.org/structure/4HSP) | [10.2210/pdb4hsp/pdb](https://doi.org/10.2210/pdb4hsp/pdb) |  |
| [4HTL](https://www.rcsb.org/structure/4HTL) | [10.2210/pdb4htl/pdb](https://doi.org/10.2210/pdb4htl/pdb) |  |
| [4IJK](https://www.rcsb.org/structure/4IJK) | [10.2210/pdb4ijk/pdb](https://doi.org/10.2210/pdb4ijk/pdb) |  |
| [4ILD](https://www.rcsb.org/structure/4ILD) | [10.2210/pdb4ild/pdb](https://doi.org/10.2210/pdb4ild/pdb) | [10.1073/pnas.1300524110](https://doi.org/10.1073/pnas.1300524110) |
| [4IQF](https://www.rcsb.org/structure/4IQF) | [10.2210/pdb4iqf/pdb](https://doi.org/10.2210/pdb4iqf/pdb) |  |
| [4IR0](https://www.rcsb.org/structure/4IR0) | [10.2210/pdb4ir0/pdb](https://doi.org/10.2210/pdb4ir0/pdb) |  |
| [4IX5](https://www.rcsb.org/structure/4IX5) | [10.2210/pdb4ix5/pdb](https://doi.org/10.2210/pdb4ix5/pdb) | [10.1007/s13238-013-3034-9](https://doi.org/10.1007/s13238-013-3034-9) |
| [4J3G](https://www.rcsb.org/structure/4J3G) | [10.2210/pdb4j3g/pdb](https://doi.org/10.2210/pdb4j3g/pdb) |  |
| [4JM7](https://www.rcsb.org/structure/4JM7) | [10.2210/pdb4jm7/pdb](https://doi.org/10.2210/pdb4jm7/pdb) | [10.1107/S0907444912029101](https://doi.org/10.1107/S0907444912029101) |
| [4JNQ](https://www.rcsb.org/structure/4JNQ) | [10.2210/pdb4jnq/pdb](https://doi.org/10.2210/pdb4jnq/pdb) |  |
| [4K6A](https://www.rcsb.org/structure/4K6A) | [10.2210/pdb4k6a/pdb](https://doi.org/10.2210/pdb4k6a/pdb) | [10.1371/journal.pone.0094816](https://doi.org/10.1371/journal.pone.0094816) |
| [4K6M](https://www.rcsb.org/structure/4K6M) | [10.2210/pdb4k6m/pdb](https://doi.org/10.2210/pdb4k6m/pdb) | [10.1371/journal.ppat.1003549](https://doi.org/10.1371/journal.ppat.1003549) |
| [4KAM](https://www.rcsb.org/structure/4KAM) | [10.2210/pdb4kam/pdb](https://doi.org/10.2210/pdb4kam/pdb) | [10.1016/j.tube.2014.12.003](https://doi.org/10.1016/j.tube.2014.12.003) |
| [4KZP](https://www.rcsb.org/structure/4KZP) | [10.2210/pdb4kzp/pdb](https://doi.org/10.2210/pdb4kzp/pdb) |  |
| [4L2Z](https://www.rcsb.org/structure/4L2Z) | [10.2210/pdb4l2z/pdb](https://doi.org/10.2210/pdb4l2z/pdb) | [10.1111/febs.12784](https://doi.org/10.1111/febs.12784) |
| [4LSO](https://www.rcsb.org/structure/4LSO) | [10.2210/pdb4lso/pdb](https://doi.org/10.2210/pdb4lso/pdb) | [10.1128/mBio.01867-15](https://doi.org/10.1128/mBio.01867-15) |
| [4LZH](https://www.rcsb.org/structure/4LZH) | [10.2210/pdb4lzh/pdb](https://doi.org/10.2210/pdb4lzh/pdb) |  |
| [4M0J](https://www.rcsb.org/structure/4M0J) | [10.2210/pdb4m0j/pdb](https://doi.org/10.2210/pdb4m0j/pdb) |  |
| [4M9A](https://www.rcsb.org/structure/4M9A) | [10.2210/pdb4m9a/pdb](https://doi.org/10.2210/pdb4m9a/pdb) |  |
| [4MUQ](https://www.rcsb.org/structure/4MUQ) | [10.2210/pdb4muq/pdb](https://doi.org/10.2210/pdb4muq/pdb) | [10.1073/pnas.1402259111](https://doi.org/10.1073/pnas.1402259111) |
| [4NNQ](https://www.rcsb.org/structure/4NNQ) | [10.2210/pdb4nnq/pdb](https://doi.org/10.2210/pdb4nnq/pdb) |  |
| [4NTL](https://www.rcsb.org/structure/4NTL) | [10.2210/pdb4ntl/pdb](https://doi.org/10.2210/pdb4ntl/pdb) |  |
| [4NVT](https://www.rcsb.org/structure/4NVT) | [10.2210/pdb4nvt/pdb](https://doi.org/10.2210/pdb4nvt/pdb) |  |
| [4O0N](https://www.rcsb.org/structure/4O0N) | [10.2210/pdb4o0n/pdb](https://doi.org/10.2210/pdb4o0n/pdb) | [10.3389/fcimb.2018.00352](https://doi.org/10.3389/fcimb.2018.00352) |
| [4ODJ](https://www.rcsb.org/structure/4ODJ) | [10.2210/pdb4odj/pdb](https://doi.org/10.2210/pdb4odj/pdb) |  |
| [4OHC](https://www.rcsb.org/structure/4OHC) | [10.2210/pdb4ohc/pdb](https://doi.org/10.2210/pdb4ohc/pdb) |  |
| [4P9A](https://www.rcsb.org/structure/4P9A) | [10.2210/pdb4p9a/pdb](https://doi.org/10.2210/pdb4p9a/pdb) | [10.1038/srep05944](https://doi.org/10.1038/srep05944) |
| [4PR9](https://www.rcsb.org/structure/4PR9) | [10.2210/pdb4pr9/pdb](https://doi.org/10.2210/pdb4pr9/pdb) |  |
| [4Q32](https://www.rcsb.org/structure/4Q32) | [10.2210/pdb4q32/pdb](https://doi.org/10.2210/pdb4q32/pdb) | [10.1074/jbc.M114.619767](https://doi.org/10.1074/jbc.M114.619767) |
| [4Q94](https://www.rcsb.org/structure/4Q94) | [10.2210/pdb4q94/pdb](https://doi.org/10.2210/pdb4q94/pdb) | [10.1038/nsmb.2853](https://doi.org/10.1038/nsmb.2853) |
| [4QGR](https://www.rcsb.org/structure/4QGR) | [10.2210/pdb4qgr/pdb](https://doi.org/10.2210/pdb4qgr/pdb) |  |
| [4QKG](https://www.rcsb.org/structure/4QKG) | [10.2210/pdb4qkg/pdb](https://doi.org/10.2210/pdb4qkg/pdb) | [10.1107/S1399004714027928](https://doi.org/10.1107/S1399004714027928) |
| [4QKI](https://www.rcsb.org/structure/4QKI) | [10.2210/pdb4qki/pdb](https://doi.org/10.2210/pdb4qki/pdb) | [10.1107/S1399004714027928](https://doi.org/10.1107/S1399004714027928) |
| [4QQD](https://www.rcsb.org/structure/4QQD) | [10.2210/pdb4qqd/pdb](https://doi.org/10.2210/pdb4qqd/pdb) | [10.1038/s41467-022-33229-5](https://doi.org/10.1038/s41467-022-33229-5) |
| [4R4K](https://www.rcsb.org/structure/4R4K) | [10.2210/pdb4r4k/pdb](https://doi.org/10.2210/pdb4r4k/pdb) |  |
| [4R7R](https://www.rcsb.org/structure/4R7R) | [10.2210/pdb4r7r/pdb](https://doi.org/10.2210/pdb4r7r/pdb) |  |
| [4R8F](https://www.rcsb.org/structure/4R8F) | [10.2210/pdb4r8f/pdb](https://doi.org/10.2210/pdb4r8f/pdb) | [10.1080/15548627.2015.1067363](https://doi.org/10.1080/15548627.2015.1067363) |
| [4RDU](https://www.rcsb.org/structure/4RDU) | [10.2210/pdb4rdu/pdb](https://doi.org/10.2210/pdb4rdu/pdb) |  |
| [4TNN](https://www.rcsb.org/structure/4TNN) | [10.2210/pdb4tnn/pdb](https://doi.org/10.2210/pdb4tnn/pdb) | [10.1002/pro.2861](https://doi.org/10.1002/pro.2861) |
| [4TWN](https://www.rcsb.org/structure/4TWN) | [10.2210/pdb4twn/pdb](https://doi.org/10.2210/pdb4twn/pdb) | [10.1021/ml500355x](https://doi.org/10.1021/ml500355x) |
| [4U97](https://www.rcsb.org/structure/4U97) | [10.2210/pdb4u97/pdb](https://doi.org/10.2210/pdb4u97/pdb) | [10.1016/j.molcel.2014.08.006](https://doi.org/10.1016/j.molcel.2014.08.006) |
| [4WA7](https://www.rcsb.org/structure/4WA7) | [10.2210/pdb4wa7/pdb](https://doi.org/10.2210/pdb4wa7/pdb) | [10.1158/1541-7786.MCR-15-0203](https://doi.org/10.1158/1541-7786.MCR-15-0203) |
| [4WI1](https://www.rcsb.org/structure/4WI1) | [10.2210/pdb4wi1/pdb](https://doi.org/10.2210/pdb4wi1/pdb) | [10.1021/acsinfecdis.6b00078](https://doi.org/10.1021/acsinfecdis.6b00078) |
| [4X54](https://www.rcsb.org/structure/4X54) | [10.2210/pdb4x54/pdb](https://doi.org/10.2210/pdb4x54/pdb) |  |
| [4X8Y](https://www.rcsb.org/structure/4X8Y) | [10.2210/pdb4x8y/pdb](https://doi.org/10.2210/pdb4x8y/pdb) | [10.1038/ncomms11030](https://doi.org/10.1038/ncomms11030) |
| [4XEA](https://www.rcsb.org/structure/4XEA) | [10.2210/pdb4xea/pdb](https://doi.org/10.2210/pdb4xea/pdb) |  |
| [4XGU](https://www.rcsb.org/structure/4XGU) | [10.2210/pdb4xgu/pdb](https://doi.org/10.2210/pdb4xgu/pdb) | [10.7554/eLife.07367](https://doi.org/10.7554/eLife.07367) |
| [4XYD](https://www.rcsb.org/structure/4XYD) | [10.2210/pdb4xyd/pdb](https://doi.org/10.2210/pdb4xyd/pdb) | [10.1021/acs.biochem.6b00332](https://doi.org/10.1021/acs.biochem.6b00332) |
| [4Y0E](https://www.rcsb.org/structure/4Y0E) | [10.2210/pdb4y0e/pdb](https://doi.org/10.2210/pdb4y0e/pdb) |  |
| [4YPM](https://www.rcsb.org/structure/4YPM) | [10.2210/pdb4ypm/pdb](https://doi.org/10.2210/pdb4ypm/pdb) | [10.1016/j.str.2016.03.003](https://doi.org/10.1016/j.str.2016.03.003) |
| [4Z3U](https://www.rcsb.org/structure/4Z3U) | [10.2210/pdb4z3u/pdb](https://doi.org/10.2210/pdb4z3u/pdb) | [10.15252/embj.201592359](https://doi.org/10.15252/embj.201592359) |
| [4ZQN](https://www.rcsb.org/structure/4ZQN) | [10.2210/pdb4zqn/pdb](https://doi.org/10.2210/pdb4zqn/pdb) | [10.1371/journal.pone.0138976](https://doi.org/10.1371/journal.pone.0138976) |
| [4ZR8](https://www.rcsb.org/structure/4ZR8) | [10.2210/pdb4zr8/pdb](https://doi.org/10.2210/pdb4zr8/pdb) |  |
| [5AUI](https://www.rcsb.org/structure/5AUI) | [10.2210/pdb5aui/pdb](https://doi.org/10.2210/pdb5aui/pdb) | [10.1021/acs.biochem.5b00601](https://doi.org/10.1021/acs.biochem.5b00601) |
| [5B48](https://www.rcsb.org/structure/5B48) | [10.2210/pdb5b48/pdb](https://doi.org/10.2210/pdb5b48/pdb) | [10.1038/srep33061](https://doi.org/10.1038/srep33061) |
| [5BP7](https://www.rcsb.org/structure/5BP7) | [10.2210/pdb5bp7/pdb](https://doi.org/10.2210/pdb5bp7/pdb) |  |
| [5BWD](https://www.rcsb.org/structure/5BWD) | [10.2210/pdb5bwd/pdb](https://doi.org/10.2210/pdb5bwd/pdb) | [10.1074/jbc.M115.670737](https://doi.org/10.1074/jbc.M115.670737) |
| [5BXG](https://www.rcsb.org/structure/5BXG) | [10.2210/pdb5bxg/pdb](https://doi.org/10.2210/pdb5bxg/pdb) |  |
| [5BXI](https://www.rcsb.org/structure/5BXI) | [10.2210/pdb5bxi/pdb](https://doi.org/10.2210/pdb5bxi/pdb) | [10.3389/fcimb.2018.00352](https://doi.org/10.3389/fcimb.2018.00352) |
| [5C50](https://www.rcsb.org/structure/5C50) | [10.2210/pdb5c50/pdb](https://doi.org/10.2210/pdb5c50/pdb) | [10.1016/j.str.2015.07.011](https://doi.org/10.1016/j.str.2015.07.011) |
| [5CJJ](https://www.rcsb.org/structure/5CJJ) | [10.2210/pdb5cjj/pdb](https://doi.org/10.2210/pdb5cjj/pdb) |  |
| [5CYZ](https://www.rcsb.org/structure/5CYZ) | [10.2210/pdb5cyz/pdb](https://doi.org/10.2210/pdb5cyz/pdb) | [10.15252/embj.201694082](https://doi.org/10.15252/embj.201694082) |
| [5CZO](https://www.rcsb.org/structure/5CZO) | [10.2210/pdb5czo/pdb](https://doi.org/10.2210/pdb5czo/pdb) | [10.15252/embj.201694082](https://doi.org/10.15252/embj.201694082) |
| [5D6A](https://www.rcsb.org/structure/5D6A) | [10.2210/pdb5d6a/pdb](https://doi.org/10.2210/pdb5d6a/pdb) |  |
| [5DUL](https://www.rcsb.org/structure/5DUL) | [10.2210/pdb5dul/pdb](https://doi.org/10.2210/pdb5dul/pdb) |  |
| [5E3I](https://www.rcsb.org/structure/5E3I) | [10.2210/pdb5e3i/pdb](https://doi.org/10.2210/pdb5e3i/pdb) |  |
| [5E7S](https://www.rcsb.org/structure/5E7S) | [10.2210/pdb5e7s/pdb](https://doi.org/10.2210/pdb5e7s/pdb) | [10.1016/j.str.2016.03.003](https://doi.org/10.1016/j.str.2016.03.003) |
| [5E9I](https://www.rcsb.org/structure/5E9I) | [10.2210/pdb5e9i/pdb](https://doi.org/10.2210/pdb5e9i/pdb) | [10.1021/acschembio.5b00914](https://doi.org/10.1021/acschembio.5b00914) |
| [5EA8](https://www.rcsb.org/structure/5EA8) | [10.2210/pdb5ea8/pdb](https://doi.org/10.2210/pdb5ea8/pdb) | [10.1038/nchembio.1982](https://doi.org/10.1038/nchembio.1982) |
| [5EO9](https://www.rcsb.org/structure/5EO9) | [10.2210/pdb5eo9/pdb](https://doi.org/10.2210/pdb5eo9/pdb) | [10.1016/j.cell.2015.11.022](https://doi.org/10.1016/j.cell.2015.11.022) |
| [5EQV](https://www.rcsb.org/structure/5EQV) | [10.2210/pdb5eqv/pdb](https://doi.org/10.2210/pdb5eqv/pdb) |  |
| [5F47](https://www.rcsb.org/structure/5F47) | [10.2210/pdb5f47/pdb](https://doi.org/10.2210/pdb5f47/pdb) | [10.1021/acsinfecdis.7b00068](https://doi.org/10.1021/acsinfecdis.7b00068) |
| [5FD7](https://www.rcsb.org/structure/5FD7) | [10.2210/pdb5fd7/pdb](https://doi.org/10.2210/pdb5fd7/pdb) | [10.7554/eLife.12548](https://doi.org/10.7554/eLife.12548) |
| [5FD9](https://www.rcsb.org/structure/5FD9) | [10.2210/pdb5fd9/pdb](https://doi.org/10.2210/pdb5fd9/pdb) | [10.7554/eLife.12548](https://doi.org/10.7554/eLife.12548) |
| [5FFG](https://www.rcsb.org/structure/5FFG) | [10.2210/pdb5ffg/pdb](https://doi.org/10.2210/pdb5ffg/pdb) | [10.1038/nature21035](https://doi.org/10.1038/nature21035) |
| [5FFP](https://www.rcsb.org/structure/5FFP) | [10.2210/pdb5ffp/pdb](https://doi.org/10.2210/pdb5ffp/pdb) |  |
| [5H3L](https://www.rcsb.org/structure/5H3L) | [10.2210/pdb5h3l/pdb](https://doi.org/10.2210/pdb5h3l/pdb) | [10.1016/j.jsb.2017.01.005](https://doi.org/10.1016/j.jsb.2017.01.005) |
| [5I8F](https://www.rcsb.org/structure/5I8F) | [10.2210/pdb5i8f/pdb](https://doi.org/10.2210/pdb5i8f/pdb) | [10.3389/fpls.2016.00668](https://doi.org/10.3389/fpls.2016.00668) |
| [5IAX](https://www.rcsb.org/structure/5IAX) | [10.2210/pdb5iax/pdb](https://doi.org/10.2210/pdb5iax/pdb) | [10.1074/jbc.M116.725432](https://doi.org/10.1074/jbc.M116.725432) |
| [5IUJ](https://www.rcsb.org/structure/5IUJ) | [10.2210/pdb5iuj/pdb](https://doi.org/10.2210/pdb5iuj/pdb) | [10.7554/eLife.21422](https://doi.org/10.7554/eLife.21422) |
| [5IWL](https://www.rcsb.org/structure/5IWL) | [10.2210/pdb5iwl/pdb](https://doi.org/10.2210/pdb5iwl/pdb) | [10.1172/JCI81603](https://doi.org/10.1172/JCI81603) |
| [5J1I](https://www.rcsb.org/structure/5J1I) | [10.2210/pdb5j1i/pdb](https://doi.org/10.2210/pdb5j1i/pdb) | [10.1074/jbc.M116.732909](https://doi.org/10.1074/jbc.M116.732909) |
| [5J92](https://www.rcsb.org/structure/5J92) | [10.2210/pdb5j92/pdb](https://doi.org/10.2210/pdb5j92/pdb) |  |
| [5JLT](https://www.rcsb.org/structure/5JLT) | [10.2210/pdb5jlt/pdb](https://doi.org/10.2210/pdb5jlt/pdb) | [10.1093/nar/gky292](https://doi.org/10.1093/nar/gky292) |
| [5JQW](https://www.rcsb.org/structure/5JQW) | [10.2210/pdb5jqw/pdb](https://doi.org/10.2210/pdb5jqw/pdb) |  |
| [5JVJ](https://www.rcsb.org/structure/5JVJ) | [10.2210/pdb5jvj/pdb](https://doi.org/10.2210/pdb5jvj/pdb) | [10.1038/srep45389](https://doi.org/10.1038/srep45389) |
| [5JVL](https://www.rcsb.org/structure/5JVL) | [10.2210/pdb5jvl/pdb](https://doi.org/10.2210/pdb5jvl/pdb) | [10.1038/srep45389](https://doi.org/10.1038/srep45389) |
| [5JZQ](https://www.rcsb.org/structure/5JZQ) | [10.2210/pdb5jzq/pdb](https://doi.org/10.2210/pdb5jzq/pdb) | [10.1107/S205979831601679X](https://doi.org/10.1107/S205979831601679X) |
| [5K29](https://www.rcsb.org/structure/5K29) | [10.2210/pdb5k29/pdb](https://doi.org/10.2210/pdb5k29/pdb) |  |
| [5K54](https://www.rcsb.org/structure/5K54) | [10.2210/pdb5k54/pdb](https://doi.org/10.2210/pdb5k54/pdb) |  |
| [5K6X](https://www.rcsb.org/structure/5K6X) | [10.2210/pdb5k6x/pdb](https://doi.org/10.2210/pdb5k6x/pdb) | [10.7554/eLife.19058](https://doi.org/10.7554/eLife.19058) |
| [5K7M](https://www.rcsb.org/structure/5K7M) | [10.2210/pdb5k7m/pdb](https://doi.org/10.2210/pdb5k7m/pdb) | [10.1016/j.molcel.2016.05.041](https://doi.org/10.1016/j.molcel.2016.05.041) |
| [5K9F](https://www.rcsb.org/structure/5K9F) | [10.2210/pdb5k9f/pdb](https://doi.org/10.2210/pdb5k9f/pdb) |  |
| [5KZT](https://www.rcsb.org/structure/5KZT) | [10.2210/pdb5kzt/pdb](https://doi.org/10.2210/pdb5kzt/pdb) |  |
| [5L0A](https://www.rcsb.org/structure/5L0A) | [10.2210/pdb5l0a/pdb](https://doi.org/10.2210/pdb5l0a/pdb) |  |
| [5L0C](https://www.rcsb.org/structure/5L0C) | [10.2210/pdb5l0c/pdb](https://doi.org/10.2210/pdb5l0c/pdb) | [10.1073/pnas.1600702113](https://doi.org/10.1073/pnas.1600702113) |
| [5LP9](https://www.rcsb.org/structure/5LP9) | [10.2210/pdb5lp9/pdb](https://doi.org/10.2210/pdb5lp9/pdb) | [10.1074/jbc.RA119.008610](https://doi.org/10.1074/jbc.RA119.008610) |
| [5LXW](https://www.rcsb.org/structure/5LXW) | [10.2210/pdb5lxw/pdb](https://doi.org/10.2210/pdb5lxw/pdb) | [10.5281/zenodo.155068](https://doi.org/10.5281/zenodo.155068) |
| [5M0Z](https://www.rcsb.org/structure/5M0Z) | [10.2210/pdb5m0z/pdb](https://doi.org/10.2210/pdb5m0z/pdb) | [10.1002/anie.201608951](https://doi.org/10.1002/anie.201608951) |
| [5MXB](https://www.rcsb.org/structure/5MXB) | [10.2210/pdb5mxb/pdb](https://doi.org/10.2210/pdb5mxb/pdb) | [10.1111/febs.14455](https://doi.org/10.1111/febs.14455) |
| [5MXW](https://www.rcsb.org/structure/5MXW) | [10.2210/pdb5mxw/pdb](https://doi.org/10.2210/pdb5mxw/pdb) | [10.1111/febs.14455](https://doi.org/10.1111/febs.14455) |
| [5N15](https://www.rcsb.org/structure/5N15) | [10.2210/pdb5n15/pdb](https://doi.org/10.2210/pdb5n15/pdb) | [10.1038/ncomms15482](https://doi.org/10.1038/ncomms15482) |
| [5NHU](https://www.rcsb.org/structure/5NHU) | [10.2210/pdb5nhu/pdb](https://doi.org/10.2210/pdb5nhu/pdb) | [10.1074/jbc.M117.788042](https://doi.org/10.1074/jbc.M117.788042) |
| [5NKT](https://www.rcsb.org/structure/5NKT) | [10.2210/pdb5nkt/pdb](https://doi.org/10.2210/pdb5nkt/pdb) | [10.1074/jbc.RA119.008610](https://doi.org/10.1074/jbc.RA119.008610) |
| [5OD1](https://www.rcsb.org/structure/5OD1) | [10.2210/pdb5od1/pdb](https://doi.org/10.2210/pdb5od1/pdb) | [10.1126/science.aau3744](https://doi.org/10.1126/science.aau3744) |
| [5OD9](https://www.rcsb.org/structure/5OD9) | [10.2210/pdb5od9/pdb](https://doi.org/10.2210/pdb5od9/pdb) | [10.1126/science.aau3744](https://doi.org/10.1126/science.aau3744) |
| [5OHC](https://www.rcsb.org/structure/5OHC) | [10.2210/pdb5ohc/pdb](https://doi.org/10.2210/pdb5ohc/pdb) | [10.1107/S2052252519005372](https://doi.org/10.1107/S2052252519005372) |
| [5OI1](https://www.rcsb.org/structure/5OI1) | [10.2210/pdb5oi1/pdb](https://doi.org/10.2210/pdb5oi1/pdb) | [10.1107/S2052252519005372](https://doi.org/10.1107/S2052252519005372) |
| [5ONT](https://www.rcsb.org/structure/5ONT) | [10.2210/pdb5ont/pdb](https://doi.org/10.2210/pdb5ont/pdb) | [10.1107/S2052252519005372](https://doi.org/10.1107/S2052252519005372) |
| [5ONZ](https://www.rcsb.org/structure/5ONZ) | [10.2210/pdb5onz/pdb](https://doi.org/10.2210/pdb5onz/pdb) | [10.1107/S2052252519005372](https://doi.org/10.1107/S2052252519005372) |
| [5OO2](https://www.rcsb.org/structure/5OO2) | [10.2210/pdb5oo2/pdb](https://doi.org/10.2210/pdb5oo2/pdb) | [10.1107/S2052252519005372](https://doi.org/10.1107/S2052252519005372) |
| [5OOH](https://www.rcsb.org/structure/5OOH) | [10.2210/pdb5ooh/pdb](https://doi.org/10.2210/pdb5ooh/pdb) | [10.1074/jbc.RA118.001803](https://doi.org/10.1074/jbc.RA118.001803) |
| [5OPE](https://www.rcsb.org/structure/5OPE) | [10.2210/pdb5ope/pdb](https://doi.org/10.2210/pdb5ope/pdb) | [10.1016/j.str.2017.12.003](https://doi.org/10.1016/j.str.2017.12.003) |
| [5RG0](https://www.rcsb.org/structure/5RG0) | [10.2210/pdb5rg0/pdb](https://doi.org/10.2210/pdb5rg0/pdb) | [10.1038/s41467-020-18709-w](https://doi.org/10.1038/s41467-020-18709-w) |
| [5RSM](https://www.rcsb.org/structure/5RSM) | [10.2210/pdb5rsm/pdb](https://doi.org/10.2210/pdb5rsm/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RSN](https://www.rcsb.org/structure/5RSN) | [10.2210/pdb5rsn/pdb](https://doi.org/10.2210/pdb5rsn/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RSO](https://www.rcsb.org/structure/5RSO) | [10.2210/pdb5rso/pdb](https://doi.org/10.2210/pdb5rso/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RSP](https://www.rcsb.org/structure/5RSP) | [10.2210/pdb5rsp/pdb](https://doi.org/10.2210/pdb5rsp/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RSQ](https://www.rcsb.org/structure/5RSQ) | [10.2210/pdb5rsq/pdb](https://doi.org/10.2210/pdb5rsq/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RSR](https://www.rcsb.org/structure/5RSR) | [10.2210/pdb5rsr/pdb](https://doi.org/10.2210/pdb5rsr/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RSS](https://www.rcsb.org/structure/5RSS) | [10.2210/pdb5rss/pdb](https://doi.org/10.2210/pdb5rss/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RST](https://www.rcsb.org/structure/5RST) | [10.2210/pdb5rst/pdb](https://doi.org/10.2210/pdb5rst/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RSU](https://www.rcsb.org/structure/5RSU) | [10.2210/pdb5rsu/pdb](https://doi.org/10.2210/pdb5rsu/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RSV](https://www.rcsb.org/structure/5RSV) | [10.2210/pdb5rsv/pdb](https://doi.org/10.2210/pdb5rsv/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RSW](https://www.rcsb.org/structure/5RSW) | [10.2210/pdb5rsw/pdb](https://doi.org/10.2210/pdb5rsw/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RSX](https://www.rcsb.org/structure/5RSX) | [10.2210/pdb5rsx/pdb](https://doi.org/10.2210/pdb5rsx/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RSY](https://www.rcsb.org/structure/5RSY) | [10.2210/pdb5rsy/pdb](https://doi.org/10.2210/pdb5rsy/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RSZ](https://www.rcsb.org/structure/5RSZ) | [10.2210/pdb5rsz/pdb](https://doi.org/10.2210/pdb5rsz/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RT0](https://www.rcsb.org/structure/5RT0) | [10.2210/pdb5rt0/pdb](https://doi.org/10.2210/pdb5rt0/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RT1](https://www.rcsb.org/structure/5RT1) | [10.2210/pdb5rt1/pdb](https://doi.org/10.2210/pdb5rt1/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RT2](https://www.rcsb.org/structure/5RT2) | [10.2210/pdb5rt2/pdb](https://doi.org/10.2210/pdb5rt2/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RT3](https://www.rcsb.org/structure/5RT3) | [10.2210/pdb5rt3/pdb](https://doi.org/10.2210/pdb5rt3/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RT4](https://www.rcsb.org/structure/5RT4) | [10.2210/pdb5rt4/pdb](https://doi.org/10.2210/pdb5rt4/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RT5](https://www.rcsb.org/structure/5RT5) | [10.2210/pdb5rt5/pdb](https://doi.org/10.2210/pdb5rt5/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RT6](https://www.rcsb.org/structure/5RT6) | [10.2210/pdb5rt6/pdb](https://doi.org/10.2210/pdb5rt6/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RT7](https://www.rcsb.org/structure/5RT7) | [10.2210/pdb5rt7/pdb](https://doi.org/10.2210/pdb5rt7/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RT8](https://www.rcsb.org/structure/5RT8) | [10.2210/pdb5rt8/pdb](https://doi.org/10.2210/pdb5rt8/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RT9](https://www.rcsb.org/structure/5RT9) | [10.2210/pdb5rt9/pdb](https://doi.org/10.2210/pdb5rt9/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RTA](https://www.rcsb.org/structure/5RTA) | [10.2210/pdb5rta/pdb](https://doi.org/10.2210/pdb5rta/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RTB](https://www.rcsb.org/structure/5RTB) | [10.2210/pdb5rtb/pdb](https://doi.org/10.2210/pdb5rtb/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RTC](https://www.rcsb.org/structure/5RTC) | [10.2210/pdb5rtc/pdb](https://doi.org/10.2210/pdb5rtc/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RTD](https://www.rcsb.org/structure/5RTD) | [10.2210/pdb5rtd/pdb](https://doi.org/10.2210/pdb5rtd/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RVH](https://www.rcsb.org/structure/5RVH) | [10.2210/pdb5rvh/pdb](https://doi.org/10.2210/pdb5rvh/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5RVI](https://www.rcsb.org/structure/5RVI) | [10.2210/pdb5rvi/pdb](https://doi.org/10.2210/pdb5rvi/pdb) | [10.1126/sciadv.abf8711](https://doi.org/10.1126/sciadv.abf8711) |
| [5SP1](https://www.rcsb.org/structure/5SP1) | [10.2210/pdb5sp1/pdb](https://doi.org/10.2210/pdb5sp1/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SP2](https://www.rcsb.org/structure/5SP2) | [10.2210/pdb5sp2/pdb](https://doi.org/10.2210/pdb5sp2/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SP3](https://www.rcsb.org/structure/5SP3) | [10.2210/pdb5sp3/pdb](https://doi.org/10.2210/pdb5sp3/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SP4](https://www.rcsb.org/structure/5SP4) | [10.2210/pdb5sp4/pdb](https://doi.org/10.2210/pdb5sp4/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SP6](https://www.rcsb.org/structure/5SP6) | [10.2210/pdb5sp6/pdb](https://doi.org/10.2210/pdb5sp6/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SS0](https://www.rcsb.org/structure/5SS0) | [10.2210/pdb5ss0/pdb](https://doi.org/10.2210/pdb5ss0/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SS1](https://www.rcsb.org/structure/5SS1) | [10.2210/pdb5ss1/pdb](https://doi.org/10.2210/pdb5ss1/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SS2](https://www.rcsb.org/structure/5SS2) | [10.2210/pdb5ss2/pdb](https://doi.org/10.2210/pdb5ss2/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SS3](https://www.rcsb.org/structure/5SS3) | [10.2210/pdb5ss3/pdb](https://doi.org/10.2210/pdb5ss3/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SS4](https://www.rcsb.org/structure/5SS4) | [10.2210/pdb5ss4/pdb](https://doi.org/10.2210/pdb5ss4/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SS5](https://www.rcsb.org/structure/5SS5) | [10.2210/pdb5ss5/pdb](https://doi.org/10.2210/pdb5ss5/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SS6](https://www.rcsb.org/structure/5SS6) | [10.2210/pdb5ss6/pdb](https://doi.org/10.2210/pdb5ss6/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SS7](https://www.rcsb.org/structure/5SS7) | [10.2210/pdb5ss7/pdb](https://doi.org/10.2210/pdb5ss7/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SS8](https://www.rcsb.org/structure/5SS8) | [10.2210/pdb5ss8/pdb](https://doi.org/10.2210/pdb5ss8/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SS9](https://www.rcsb.org/structure/5SS9) | [10.2210/pdb5ss9/pdb](https://doi.org/10.2210/pdb5ss9/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SSA](https://www.rcsb.org/structure/5SSA) | [10.2210/pdb5ssa/pdb](https://doi.org/10.2210/pdb5ssa/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SSB](https://www.rcsb.org/structure/5SSB) | [10.2210/pdb5ssb/pdb](https://doi.org/10.2210/pdb5ssb/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SSC](https://www.rcsb.org/structure/5SSC) | [10.2210/pdb5ssc/pdb](https://doi.org/10.2210/pdb5ssc/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SSD](https://www.rcsb.org/structure/5SSD) | [10.2210/pdb5ssd/pdb](https://doi.org/10.2210/pdb5ssd/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SSE](https://www.rcsb.org/structure/5SSE) | [10.2210/pdb5sse/pdb](https://doi.org/10.2210/pdb5sse/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SSF](https://www.rcsb.org/structure/5SSF) | [10.2210/pdb5ssf/pdb](https://doi.org/10.2210/pdb5ssf/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SSG](https://www.rcsb.org/structure/5SSG) | [10.2210/pdb5ssg/pdb](https://doi.org/10.2210/pdb5ssg/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SSH](https://www.rcsb.org/structure/5SSH) | [10.2210/pdb5ssh/pdb](https://doi.org/10.2210/pdb5ssh/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SSI](https://www.rcsb.org/structure/5SSI) | [10.2210/pdb5ssi/pdb](https://doi.org/10.2210/pdb5ssi/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SSJ](https://www.rcsb.org/structure/5SSJ) | [10.2210/pdb5ssj/pdb](https://doi.org/10.2210/pdb5ssj/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SSK](https://www.rcsb.org/structure/5SSK) | [10.2210/pdb5ssk/pdb](https://doi.org/10.2210/pdb5ssk/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SSL](https://www.rcsb.org/structure/5SSL) | [10.2210/pdb5ssl/pdb](https://doi.org/10.2210/pdb5ssl/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SSM](https://www.rcsb.org/structure/5SSM) | [10.2210/pdb5ssm/pdb](https://doi.org/10.2210/pdb5ssm/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SSN](https://www.rcsb.org/structure/5SSN) | [10.2210/pdb5ssn/pdb](https://doi.org/10.2210/pdb5ssn/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SSO](https://www.rcsb.org/structure/5SSO) | [10.2210/pdb5sso/pdb](https://doi.org/10.2210/pdb5sso/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SSP](https://www.rcsb.org/structure/5SSP) | [10.2210/pdb5ssp/pdb](https://doi.org/10.2210/pdb5ssp/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SSQ](https://www.rcsb.org/structure/5SSQ) | [10.2210/pdb5ssq/pdb](https://doi.org/10.2210/pdb5ssq/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SSR](https://www.rcsb.org/structure/5SSR) | [10.2210/pdb5ssr/pdb](https://doi.org/10.2210/pdb5ssr/pdb) | [10.1073/pnas.2212931120](https://doi.org/10.1073/pnas.2212931120) |
| [5SWV](https://www.rcsb.org/structure/5SWV) | [10.2210/pdb5swv/pdb](https://doi.org/10.2210/pdb5swv/pdb) |  |
| [5T4N](https://www.rcsb.org/structure/5T4N) | [10.2210/pdb5t4n/pdb](https://doi.org/10.2210/pdb5t4n/pdb) | [10.1016/j.str.2017.01.014](https://doi.org/10.1016/j.str.2017.01.014) |
| [5T8K](https://www.rcsb.org/structure/5T8K) | [10.2210/pdb5t8k/pdb](https://doi.org/10.2210/pdb5t8k/pdb) |  |
| [5TDX](https://www.rcsb.org/structure/5TDX) | [10.2210/pdb5tdx/pdb](https://doi.org/10.2210/pdb5tdx/pdb) | [10.1371/journal.pone.0235341](https://doi.org/10.1371/journal.pone.0235341) |
| [5TEY](https://www.rcsb.org/structure/5TEY) | [10.2210/pdb5tey/pdb](https://doi.org/10.2210/pdb5tey/pdb) |  |
| [5TGD](https://www.rcsb.org/structure/5TGD) | [10.2210/pdb5tgd/pdb](https://doi.org/10.2210/pdb5tgd/pdb) | [10.1107/S2053230X21013078](https://doi.org/10.1107/S2053230X21013078) |
| [5TOJ](https://www.rcsb.org/structure/5TOJ) | [10.2210/pdb5toj/pdb](https://doi.org/10.2210/pdb5toj/pdb) | [10.1038/ncomms14158](https://doi.org/10.1038/ncomms14158) |
| [5TTA](https://www.rcsb.org/structure/5TTA) | [10.2210/pdb5tta/pdb](https://doi.org/10.2210/pdb5tta/pdb) | [10.1128/MRA.00507-23](https://doi.org/10.1128/MRA.00507-23) |
| [5TZP](https://www.rcsb.org/structure/5TZP) | [10.2210/pdb5tzp/pdb](https://doi.org/10.2210/pdb5tzp/pdb) | [10.1074/jbc.M116.768879](https://doi.org/10.1074/jbc.M116.768879) |
| [5UAI](https://www.rcsb.org/structure/5UAI) | [10.2210/pdb5uai/pdb](https://doi.org/10.2210/pdb5uai/pdb) |  |
| [5UBE](https://www.rcsb.org/structure/5UBE) | [10.2210/pdb5ube/pdb](https://doi.org/10.2210/pdb5ube/pdb) | [10.1093/nar/gkw1288](https://doi.org/10.1093/nar/gkw1288) |
| [5UDF](https://www.rcsb.org/structure/5UDF) | [10.2210/pdb5udf/pdb](https://doi.org/10.2210/pdb5udf/pdb) |  |
| [5UK3](https://www.rcsb.org/structure/5UK3) | [10.2210/pdb5uk3/pdb](https://doi.org/10.2210/pdb5uk3/pdb) | [10.1021/acs.jafc.7b01333](https://doi.org/10.1021/acs.jafc.7b01333) |
| [5UNA](https://www.rcsb.org/structure/5UNA) | [10.2210/pdb5una/pdb](https://doi.org/10.2210/pdb5una/pdb) |  |
| [5UTK](https://www.rcsb.org/structure/5UTK) | [10.2210/pdb5utk/pdb](https://doi.org/10.2210/pdb5utk/pdb) | [10.1073/pnas.1617800114](https://doi.org/10.1073/pnas.1617800114) |
| [5V01](https://www.rcsb.org/structure/5V01) | [10.2210/pdb5v01/pdb](https://doi.org/10.2210/pdb5v01/pdb) |  |
| [5V8T](https://www.rcsb.org/structure/5V8T) | [10.2210/pdb5v8t/pdb](https://doi.org/10.2210/pdb5v8t/pdb) |  |
| [5VC8](https://www.rcsb.org/structure/5VC8) | [10.2210/pdb5vc8/pdb](https://doi.org/10.2210/pdb5vc8/pdb) | [10.1016/j.bbrc.2021.07.017](https://doi.org/10.1016/j.bbrc.2021.07.017) |
| [5VCT](https://www.rcsb.org/structure/5VCT) | [10.2210/pdb5vct/pdb](https://doi.org/10.2210/pdb5vct/pdb) |  |
| [5VP5](https://www.rcsb.org/structure/5VP5) | [10.2210/pdb5vp5/pdb](https://doi.org/10.2210/pdb5vp5/pdb) | [10.1107/S2053230X2400356X](https://doi.org/10.1107/S2053230X2400356X) |
| [5VT6](https://www.rcsb.org/structure/5VT6) | [10.2210/pdb5vt6/pdb](https://doi.org/10.2210/pdb5vt6/pdb) |  |
| [5VVW](https://www.rcsb.org/structure/5VVW) | [10.2210/pdb5vvw/pdb](https://doi.org/10.2210/pdb5vvw/pdb) |  |
| [5VYP](https://www.rcsb.org/structure/5VYP) | [10.2210/pdb5vyp/pdb](https://doi.org/10.2210/pdb5vyp/pdb) | [10.1002/1873-3468.12761](https://doi.org/10.1002/1873-3468.12761) |
| [5VZR](https://www.rcsb.org/structure/5VZR) | [10.2210/pdb5vzr/pdb](https://doi.org/10.2210/pdb5vzr/pdb) | [10.1073/pnas.1707304114](https://doi.org/10.1073/pnas.1707304114) |
| [5W23](https://www.rcsb.org/structure/5W23) | [10.2210/pdb5w23/pdb](https://doi.org/10.2210/pdb5w23/pdb) | [10.1038/s41467-017-01858-w](https://doi.org/10.1038/s41467-017-01858-w) |
| [5W9Q](https://www.rcsb.org/structure/5W9Q) | [10.2210/pdb5w9q/pdb](https://doi.org/10.2210/pdb5w9q/pdb) | [10.1016/j.str.2017.11.022](https://doi.org/10.1016/j.str.2017.11.022) |
| [5WB0](https://www.rcsb.org/structure/5WB0) | [10.2210/pdb5wb0/pdb](https://doi.org/10.2210/pdb5wb0/pdb) | [10.1038/s41467-017-01708-9](https://doi.org/10.1038/s41467-017-01708-9) |
| [5WCF](https://www.rcsb.org/structure/5WCF) | [10.2210/pdb5wcf/pdb](https://doi.org/10.2210/pdb5wcf/pdb) |  |
| [5WDE](https://www.rcsb.org/structure/5WDE) | [10.2210/pdb5wde/pdb](https://doi.org/10.2210/pdb5wde/pdb) | [10.1038/s41598-017-14754-6](https://doi.org/10.1038/s41598-017-14754-6) |
| [5WIF](https://www.rcsb.org/structure/5WIF) | [10.2210/pdb5wif/pdb](https://doi.org/10.2210/pdb5wif/pdb) |  |
| [5WS4](https://www.rcsb.org/structure/5WS4) | [10.2210/pdb5ws4/pdb](https://doi.org/10.2210/pdb5ws4/pdb) | [10.1038/s41467-017-01399-2](https://doi.org/10.1038/s41467-017-01399-2) |
| [5Y78](https://www.rcsb.org/structure/5Y78) | [10.2210/pdb5y78/pdb](https://doi.org/10.2210/pdb5y78/pdb) | [10.1038/s41477-017-0022-8](https://doi.org/10.1038/s41477-017-0022-8) |
| [5Y79](https://www.rcsb.org/structure/5Y79) | [10.2210/pdb5y79/pdb](https://doi.org/10.2210/pdb5y79/pdb) | [10.1038/s41477-017-0022-8](https://doi.org/10.1038/s41477-017-0022-8) |
| [5YHL](https://www.rcsb.org/structure/5YHL) | [10.2210/pdb5yhl/pdb](https://doi.org/10.2210/pdb5yhl/pdb) | [10.1038/s41589-018-0131-3](https://doi.org/10.1038/s41589-018-0131-3) |
| [5YR1](https://www.rcsb.org/structure/5YR1) | [10.2210/pdb5yr1/pdb](https://doi.org/10.2210/pdb5yr1/pdb) | [10.1039/c7cc08689j](https://doi.org/10.1039/c7cc08689j) |
| [5ZHX](https://www.rcsb.org/structure/5ZHX) | [10.2210/pdb5zhx/pdb](https://doi.org/10.2210/pdb5zhx/pdb) | [10.1073/pnas.1804740115](https://doi.org/10.1073/pnas.1804740115) |
| [5ZIH](https://www.rcsb.org/structure/5ZIH) | [10.2210/pdb5zih/pdb](https://doi.org/10.2210/pdb5zih/pdb) | [10.1038/s41467-018-06421-9](https://doi.org/10.1038/s41467-018-06421-9) |
| [5ZIL](https://www.rcsb.org/structure/5ZIL) | [10.2210/pdb5zil/pdb](https://doi.org/10.2210/pdb5zil/pdb) | [10.1038/s41598-018-31370-0](https://doi.org/10.1038/s41598-018-31370-0) |
| [5ZIQ](https://www.rcsb.org/structure/5ZIQ) | [10.2210/pdb5ziq/pdb](https://doi.org/10.2210/pdb5ziq/pdb) | [10.1111/febs.14713](https://doi.org/10.1111/febs.14713) |
| [5ZLE](https://www.rcsb.org/structure/5ZLE) | [10.2210/pdb5zle/pdb](https://doi.org/10.2210/pdb5zle/pdb) | [10.1038/s42003-018-0121-8](https://doi.org/10.1038/s42003-018-0121-8) |
| [5ZLG](https://www.rcsb.org/structure/5ZLG) | [10.2210/pdb5zlg/pdb](https://doi.org/10.2210/pdb5zlg/pdb) | [10.1038/s42003-018-0121-8](https://doi.org/10.1038/s42003-018-0121-8) |
| [6AK1](https://www.rcsb.org/structure/6AK1) | [10.2210/pdb6ak1/pdb](https://doi.org/10.2210/pdb6ak1/pdb) | [10.1107/S2053230X18015844](https://doi.org/10.1107/S2053230X18015844) |
| [6AOO](https://www.rcsb.org/structure/6AOO) | [10.2210/pdb6aoo/pdb](https://doi.org/10.2210/pdb6aoo/pdb) | [10.1128/mra.00200-25](https://doi.org/10.1128/mra.00200-25) |
| [6APH](https://www.rcsb.org/structure/6APH) | [10.2210/pdb6aph/pdb](https://doi.org/10.2210/pdb6aph/pdb) |  |
| [6B3I](https://www.rcsb.org/structure/6B3I) | [10.2210/pdb6b3i/pdb](https://doi.org/10.2210/pdb6b3i/pdb) | [10.1074/jbc.RA118.004571](https://doi.org/10.1074/jbc.RA118.004571) |
| [6BGA](https://www.rcsb.org/structure/6BGA) | [10.2210/pdb6bga/pdb](https://doi.org/10.2210/pdb6bga/pdb) | [10.1073/pnas.1802746115](https://doi.org/10.1073/pnas.1802746115) |
| [6BHC](https://www.rcsb.org/structure/6BHC) | [10.2210/pdb6bhc/pdb](https://doi.org/10.2210/pdb6bhc/pdb) | [10.1074/jbc.RA117.000751](https://doi.org/10.1074/jbc.RA117.000751) |
| [6BLI](https://www.rcsb.org/structure/6BLI) | [10.2210/pdb6bli/pdb](https://doi.org/10.2210/pdb6bli/pdb) | [10.1371/journal.ppat.1006935](https://doi.org/10.1371/journal.ppat.1006935) |
| [6BW4](https://www.rcsb.org/structure/6BW4) | [10.2210/pdb6bw4/pdb](https://doi.org/10.2210/pdb6bw4/pdb) | [10.1093/nar/gky1192](https://doi.org/10.1093/nar/gky1192) |
| [6BWT](https://www.rcsb.org/structure/6BWT) | [10.2210/pdb6bwt/pdb](https://doi.org/10.2210/pdb6bwt/pdb) |  |
| [6BY9](https://www.rcsb.org/structure/6BY9) | [10.2210/pdb6by9/pdb](https://doi.org/10.2210/pdb6by9/pdb) |  |
| [6CCT](https://www.rcsb.org/structure/6CCT) | [10.2210/pdb6cct/pdb](https://doi.org/10.2210/pdb6cct/pdb) | [10.1038/s41589-018-0036-1](https://doi.org/10.1038/s41589-018-0036-1) |
| [6CK7](https://www.rcsb.org/structure/6CK7) | [10.2210/pdb6ck7/pdb](https://doi.org/10.2210/pdb6ck7/pdb) | [10.1107/S2053230X25001876](https://doi.org/10.1107/S2053230X25001876) |
| [6CKN](https://www.rcsb.org/structure/6CKN) | [10.2210/pdb6ckn/pdb](https://doi.org/10.2210/pdb6ckn/pdb) | [10.1101/gad.311639.118](https://doi.org/10.1101/gad.311639.118) |
| [6CKT](https://www.rcsb.org/structure/6CKT) | [10.2210/pdb6ckt/pdb](https://doi.org/10.2210/pdb6ckt/pdb) |  |
| [6CW0](https://www.rcsb.org/structure/6CW0) | [10.2210/pdb6cw0/pdb](https://doi.org/10.2210/pdb6cw0/pdb) |  |
| [6D0P](https://www.rcsb.org/structure/6D0P) | [10.2210/pdb6d0p/pdb](https://doi.org/10.2210/pdb6d0p/pdb) |  |
| [6D4G](https://www.rcsb.org/structure/6D4G) | [10.2210/pdb6d4g/pdb](https://doi.org/10.2210/pdb6d4g/pdb) | [10.1016/j.str.2018.07.015](https://doi.org/10.1016/j.str.2018.07.015) |
| [6D52](https://www.rcsb.org/structure/6D52) | [10.2210/pdb6d52/pdb](https://doi.org/10.2210/pdb6d52/pdb) |  |
| [6DFU](https://www.rcsb.org/structure/6DFU) | [10.2210/pdb6dfu/pdb](https://doi.org/10.2210/pdb6dfu/pdb) |  |
| [6DHW](https://www.rcsb.org/structure/6DHW) | [10.2210/pdb6dhw/pdb](https://doi.org/10.2210/pdb6dhw/pdb) | [10.1371/journal.pone.0209345](https://doi.org/10.1371/journal.pone.0209345) |
| [6DKM](https://www.rcsb.org/structure/6DKM) | [10.2210/pdb6dkm/pdb](https://doi.org/10.2210/pdb6dkm/pdb) | [10.1038/s41586-018-0802-y](https://doi.org/10.1038/s41586-018-0802-y) |
| [6DM6](https://www.rcsb.org/structure/6DM6) | [10.2210/pdb6dm6/pdb](https://doi.org/10.2210/pdb6dm6/pdb) |  |
| [6E7L](https://www.rcsb.org/structure/6E7L) | [10.2210/pdb6e7l/pdb](https://doi.org/10.2210/pdb6e7l/pdb) | [10.1107/S2053230X19012172](https://doi.org/10.1107/S2053230X19012172) |
| [6E80](https://www.rcsb.org/structure/6E80) | [10.2210/pdb6e80/pdb](https://doi.org/10.2210/pdb6e80/pdb) | [10.1016/j.chembiol.2019.04.012](https://doi.org/10.1016/j.chembiol.2019.04.012) |
| [6EXI](https://www.rcsb.org/structure/6EXI) | [10.2210/pdb6exi/pdb](https://doi.org/10.2210/pdb6exi/pdb) | [10.3389/fmicb.2018.00505](https://doi.org/10.3389/fmicb.2018.00505) |
| [6F3O](https://www.rcsb.org/structure/6F3O) | [10.2210/pdb6f3o/pdb](https://doi.org/10.2210/pdb6f3o/pdb) | [10.1038/s41598-018-29535-y](https://doi.org/10.1038/s41598-018-29535-y) |
| [6FRL](https://www.rcsb.org/structure/6FRL) | [10.2210/pdb6frl/pdb](https://doi.org/10.2210/pdb6frl/pdb) | [10.1371/journal.pone.0196797](https://doi.org/10.1371/journal.pone.0196797) |
| [6G3N](https://www.rcsb.org/structure/6G3N) | [10.2210/pdb6g3n/pdb](https://doi.org/10.2210/pdb6g3n/pdb) |  |
| [6G7D](https://www.rcsb.org/structure/6G7D) | [10.2210/pdb6g7d/pdb](https://doi.org/10.2210/pdb6g7d/pdb) | [10.1073/pnas.1813450116](https://doi.org/10.1073/pnas.1813450116) |
| [6H26](https://www.rcsb.org/structure/6H26) | [10.2210/pdb6h26/pdb](https://doi.org/10.2210/pdb6h26/pdb) |  |
| [6HWK](https://www.rcsb.org/structure/6HWK) | [10.2210/pdb6hwk/pdb](https://doi.org/10.2210/pdb6hwk/pdb) | [10.1128/mBio.00239-19](https://doi.org/10.1128/mBio.00239-19) |
| [6HWL](https://www.rcsb.org/structure/6HWL) | [10.2210/pdb6hwl/pdb](https://doi.org/10.2210/pdb6hwl/pdb) | [10.1128/mBio.00239-19](https://doi.org/10.1128/mBio.00239-19) |
| [6IS6](https://www.rcsb.org/structure/6IS6) | [10.2210/pdb6is6/pdb](https://doi.org/10.2210/pdb6is6/pdb) | [10.1038/s41586-019-1604-6](https://doi.org/10.1038/s41586-019-1604-6) |
| [6ISV](https://www.rcsb.org/structure/6ISV) | [10.2210/pdb6isv/pdb](https://doi.org/10.2210/pdb6isv/pdb) | [10.1007/s00253-019-10093-w](https://doi.org/10.1007/s00253-019-10093-w) |
| [6IU4](https://www.rcsb.org/structure/6IU4) | [10.2210/pdb6iu4/pdb](https://doi.org/10.2210/pdb6iu4/pdb) | [10.1038/s41477-019-0367-2](https://doi.org/10.1038/s41477-019-0367-2) |
| [6K4J](https://www.rcsb.org/structure/6K4J) | [10.2210/pdb6k4j/pdb](https://doi.org/10.2210/pdb6k4j/pdb) | [10.1038/s41467-020-15459-7](https://doi.org/10.1038/s41467-020-15459-7) |
| [6KMD](https://www.rcsb.org/structure/6KMD) | [10.2210/pdb6kmd/pdb](https://doi.org/10.2210/pdb6kmd/pdb) | [10.1074/jbc.RA119.011431](https://doi.org/10.1074/jbc.RA119.011431) |
| [6KME](https://www.rcsb.org/structure/6KME) | [10.2210/pdb6kme/pdb](https://doi.org/10.2210/pdb6kme/pdb) | [10.1074/jbc.RA119.011431](https://doi.org/10.1074/jbc.RA119.011431) |
| [6KR6](https://www.rcsb.org/structure/6KR6) | [10.2210/pdb6kr6/pdb](https://doi.org/10.2210/pdb6kr6/pdb) | [10.1038/s41467-020-14687-1](https://doi.org/10.1038/s41467-020-14687-1) |
| [6KUM](https://www.rcsb.org/structure/6KUM) | [10.2210/pdb6kum/pdb](https://doi.org/10.2210/pdb6kum/pdb) | [10.1093/jb/mvaa045](https://doi.org/10.1093/jb/mvaa045) |
| [6KV0](https://www.rcsb.org/structure/6KV0) | [10.2210/pdb6kv0/pdb](https://doi.org/10.2210/pdb6kv0/pdb) | [10.1093/jb/mvaa045](https://doi.org/10.1093/jb/mvaa045) |
| [6LEE](https://www.rcsb.org/structure/6LEE) | [10.2210/pdb6lee/pdb](https://doi.org/10.2210/pdb6lee/pdb) | [10.1021/acsanm.0c03129](https://doi.org/10.1021/acsanm.0c03129) |
| [6LEO](https://www.rcsb.org/structure/6LEO) | [10.2210/pdb6leo/pdb](https://doi.org/10.2210/pdb6leo/pdb) | [10.1126/sciadv.aba7637](https://doi.org/10.1126/sciadv.aba7637) |
| [6LRY](https://www.rcsb.org/structure/6LRY) | [10.2210/pdb6lry/pdb](https://doi.org/10.2210/pdb6lry/pdb) | [10.1016/j.bbrc.2019.12.091](https://doi.org/10.1016/j.bbrc.2019.12.091) |
| [6LYC](https://www.rcsb.org/structure/6LYC) | [10.2210/pdb6lyc/pdb](https://doi.org/10.2210/pdb6lyc/pdb) | [10.1016/j.chembiol.2020.06.008](https://doi.org/10.1016/j.chembiol.2020.06.008) |
| [6LZ4](https://www.rcsb.org/structure/6LZ4) | [10.2210/pdb6lz4/pdb](https://doi.org/10.2210/pdb6lz4/pdb) | [10.1093/jb/mvaa054](https://doi.org/10.1093/jb/mvaa054) |
| [6M5A](https://www.rcsb.org/structure/6M5A) | [10.2210/pdb6m5a/pdb](https://doi.org/10.2210/pdb6m5a/pdb) | [10.1371/journal.pone.0231513](https://doi.org/10.1371/journal.pone.0231513) |
| [6MDX](https://www.rcsb.org/structure/6MDX) | [10.2210/pdb6mdx/pdb](https://doi.org/10.2210/pdb6mdx/pdb) | [10.1016/j.celrep.2019.02.082](https://doi.org/10.1016/j.celrep.2019.02.082) |
| [6MJC](https://www.rcsb.org/structure/6MJC) | [10.2210/pdb6mjc/pdb](https://doi.org/10.2210/pdb6mjc/pdb) | [10.1007/s00412-019-00700-0](https://doi.org/10.1007/s00412-019-00700-0) |
| [6MOE](https://www.rcsb.org/structure/6MOE) | [10.2210/pdb6moe/pdb](https://doi.org/10.2210/pdb6moe/pdb) | [10.1126/science.aav7532](https://doi.org/10.1126/science.aav7532) |
| [6MOK](https://www.rcsb.org/structure/6MOK) | [10.2210/pdb6mok/pdb](https://doi.org/10.2210/pdb6mok/pdb) | [10.1126/science.aav7532](https://doi.org/10.1126/science.aav7532) |
| [6MOL](https://www.rcsb.org/structure/6MOL) | [10.2210/pdb6mol/pdb](https://doi.org/10.2210/pdb6mol/pdb) | [10.1126/science.aav7532](https://doi.org/10.1126/science.aav7532) |
| [6N0I](https://www.rcsb.org/structure/6N0I) | [10.2210/pdb6n0i/pdb](https://doi.org/10.2210/pdb6n0i/pdb) | [10.1128/mra.00200-25](https://doi.org/10.1128/mra.00200-25) |
| [6N1L](https://www.rcsb.org/structure/6N1L) | [10.2210/pdb6n1l/pdb](https://doi.org/10.2210/pdb6n1l/pdb) | [10.1371/journal.ppat.1007659](https://doi.org/10.1371/journal.ppat.1007659) |
| [6N31](https://www.rcsb.org/structure/6N31) | [10.2210/pdb6n31/pdb](https://doi.org/10.2210/pdb6n31/pdb) |  |
| [6N39](https://www.rcsb.org/structure/6N39) | [10.2210/pdb6n39/pdb](https://doi.org/10.2210/pdb6n39/pdb) |  |
| [6NCR](https://www.rcsb.org/structure/6NCR) | [10.2210/pdb6ncr/pdb](https://doi.org/10.2210/pdb6ncr/pdb) |  |
| [6NFD](https://www.rcsb.org/structure/6NFD) | [10.2210/pdb6nfd/pdb](https://doi.org/10.2210/pdb6nfd/pdb) |  |
| [6NKQ](https://www.rcsb.org/structure/6NKQ) | [10.2210/pdb6nkq/pdb](https://doi.org/10.2210/pdb6nkq/pdb) | [10.1107/S2053230X1901224X](https://doi.org/10.1107/S2053230X1901224X) |
| [6NM4](https://www.rcsb.org/structure/6NM4) | [10.2210/pdb6nm4/pdb](https://doi.org/10.2210/pdb6nm4/pdb) | [10.1038/s41467-019-13652-x](https://doi.org/10.1038/s41467-019-13652-x) |
| [6NQW](https://www.rcsb.org/structure/6NQW) | [10.2210/pdb6nqw/pdb](https://doi.org/10.2210/pdb6nqw/pdb) |  |
| [6NQY](https://www.rcsb.org/structure/6NQY) | [10.2210/pdb6nqy/pdb](https://doi.org/10.2210/pdb6nqy/pdb) |  |
| [6NRQ](https://www.rcsb.org/structure/6NRQ) | [10.2210/pdb6nrq/pdb](https://doi.org/10.2210/pdb6nrq/pdb) | [10.7554/eLife.41028](https://doi.org/10.7554/eLife.41028) |
| [6NRX](https://www.rcsb.org/structure/6NRX) | [10.2210/pdb6nrx/pdb](https://doi.org/10.2210/pdb6nrx/pdb) | [10.7554/eLife.41028](https://doi.org/10.7554/eLife.41028) |
| [6NRZ](https://www.rcsb.org/structure/6NRZ) | [10.2210/pdb6nrz/pdb](https://doi.org/10.2210/pdb6nrz/pdb) |  |
| [6NSM](https://www.rcsb.org/structure/6NSM) | [10.2210/pdb6nsm/pdb](https://doi.org/10.2210/pdb6nsm/pdb) | [10.1093/nar/gkae889](https://doi.org/10.1093/nar/gkae889) |
| [6NSN](https://www.rcsb.org/structure/6NSN) | [10.2210/pdb6nsn/pdb](https://doi.org/10.2210/pdb6nsn/pdb) | [10.1093/nar/gkae889](https://doi.org/10.1093/nar/gkae889) |
| [6NSR](https://www.rcsb.org/structure/6NSR) | [10.2210/pdb6nsr/pdb](https://doi.org/10.2210/pdb6nsr/pdb) | [10.1093/nar/gkae889](https://doi.org/10.1093/nar/gkae889) |
| [6NVB](https://www.rcsb.org/structure/6NVB) | [10.2210/pdb6nvb/pdb](https://doi.org/10.2210/pdb6nvb/pdb) | [10.1107/S2053230X19009610](https://doi.org/10.1107/S2053230X19009610) |
| [6NW4](https://www.rcsb.org/structure/6NW4) | [10.2210/pdb6nw4/pdb](https://doi.org/10.2210/pdb6nw4/pdb) | [10.1021/jacs.9b02731](https://doi.org/10.1021/jacs.9b02731) |
| [6O6D](https://www.rcsb.org/structure/6O6D) | [10.2210/pdb6o6d/pdb](https://doi.org/10.2210/pdb6o6d/pdb) |  |
| [6O6N](https://www.rcsb.org/structure/6O6N) | [10.2210/pdb6o6n/pdb](https://doi.org/10.2210/pdb6o6n/pdb) | [10.1038/s41467-020-17504-x](https://doi.org/10.1038/s41467-020-17504-x) |
| [6OTG](https://www.rcsb.org/structure/6OTG) | [10.2210/pdb6otg/pdb](https://doi.org/10.2210/pdb6otg/pdb) | [10.1016/j.bbrc.2019.05.064](https://doi.org/10.1016/j.bbrc.2019.05.064) |
| [6P7O](https://www.rcsb.org/structure/6P7O) | [10.2210/pdb6p7o/pdb](https://doi.org/10.2210/pdb6p7o/pdb) | [10.1016/j.molcel.2019.12.010](https://doi.org/10.1016/j.molcel.2019.12.010) |
| [6P7P](https://www.rcsb.org/structure/6P7P) | [10.2210/pdb6p7p/pdb](https://doi.org/10.2210/pdb6p7p/pdb) | [10.1016/j.molcel.2019.12.010](https://doi.org/10.1016/j.molcel.2019.12.010) |
| [6P7Q](https://www.rcsb.org/structure/6P7Q) | [10.2210/pdb6p7q/pdb](https://doi.org/10.2210/pdb6p7q/pdb) | [10.1016/j.molcel.2019.12.010](https://doi.org/10.1016/j.molcel.2019.12.010) |
| [6P80](https://www.rcsb.org/structure/6P80) | [10.2210/pdb6p80/pdb](https://doi.org/10.2210/pdb6p80/pdb) | [10.1016/j.molcel.2019.12.009](https://doi.org/10.1016/j.molcel.2019.12.009) |
| [6P8S](https://www.rcsb.org/structure/6P8S) | [10.2210/pdb6p8s/pdb](https://doi.org/10.2210/pdb6p8s/pdb) | [10.1016/j.molcel.2019.12.009](https://doi.org/10.1016/j.molcel.2019.12.009) |
| [6P8U](https://www.rcsb.org/structure/6P8U) | [10.2210/pdb6p8u/pdb](https://doi.org/10.2210/pdb6p8u/pdb) | [10.1016/j.molcel.2019.12.009](https://doi.org/10.1016/j.molcel.2019.12.009) |
| [6P8V](https://www.rcsb.org/structure/6P8V) | [10.2210/pdb6p8v/pdb](https://doi.org/10.2210/pdb6p8v/pdb) | [10.1016/j.molcel.2019.12.009](https://doi.org/10.1016/j.molcel.2019.12.009) |
| [6PDM](https://www.rcsb.org/structure/6PDM) | [10.2210/pdb6pdm/pdb](https://doi.org/10.2210/pdb6pdm/pdb) |  |
| [6QEV](https://www.rcsb.org/structure/6QEV) | [10.2210/pdb6qev/pdb](https://doi.org/10.2210/pdb6qev/pdb) | [10.1038/s41598-019-51017-y](https://doi.org/10.1038/s41598-019-51017-y) |
| [6QFK](https://www.rcsb.org/structure/6QFK) | [10.2210/pdb6qfk/pdb](https://doi.org/10.2210/pdb6qfk/pdb) | [10.1038/s41598-019-51017-y](https://doi.org/10.1038/s41598-019-51017-y) |
| [6QFO](https://www.rcsb.org/structure/6QFO) | [10.2210/pdb6qfo/pdb](https://doi.org/10.2210/pdb6qfo/pdb) | [10.1038/s41598-019-51017-y](https://doi.org/10.1038/s41598-019-51017-y) |
| [6QVS](https://www.rcsb.org/structure/6QVS) | [10.2210/pdb6qvs/pdb](https://doi.org/10.2210/pdb6qvs/pdb) | [10.1016/j.jsb.2020.107628](https://doi.org/10.1016/j.jsb.2020.107628) |
| [6R16](https://www.rcsb.org/structure/6R16) | [10.2210/pdb6r16/pdb](https://doi.org/10.2210/pdb6r16/pdb) | [10.7554/eLife.60175](https://doi.org/10.7554/eLife.60175) |
| [6RQ7](https://www.rcsb.org/structure/6RQ7) | [10.2210/pdb6rq7/pdb](https://doi.org/10.2210/pdb6rq7/pdb) | [10.1107/S2059798319013500](https://doi.org/10.1107/S2059798319013500) |
| [6RT3](https://www.rcsb.org/structure/6RT3) | [10.2210/pdb6rt3/pdb](https://doi.org/10.2210/pdb6rt3/pdb) | [10.1039/d0cp02469d](https://doi.org/10.1039/d0cp02469d) |
| [6RYG](https://www.rcsb.org/structure/6RYG) | [10.2210/pdb6ryg/pdb](https://doi.org/10.2210/pdb6ryg/pdb) | [10.1074/jbc.RA119.010271](https://doi.org/10.1074/jbc.RA119.010271) |
| [6RYN](https://www.rcsb.org/structure/6RYN) | [10.2210/pdb6ryn/pdb](https://doi.org/10.2210/pdb6ryn/pdb) | [10.1074/jbc.RA119.010271](https://doi.org/10.1074/jbc.RA119.010271) |
| [6RZP](https://www.rcsb.org/structure/6RZP) | [10.2210/pdb6rzp/pdb](https://doi.org/10.2210/pdb6rzp/pdb) | [10.1107/S2052252523003810](https://doi.org/10.1107/S2052252523003810) |
| [6S0R](https://www.rcsb.org/structure/6S0R) | [10.2210/pdb6s0r/pdb](https://doi.org/10.2210/pdb6s0r/pdb) | [10.1111/febs.15462](https://doi.org/10.1111/febs.15462) |
| [6S0V](https://www.rcsb.org/structure/6S0V) | [10.2210/pdb6s0v/pdb](https://doi.org/10.2210/pdb6s0v/pdb) | [10.1111/febs.15462](https://doi.org/10.1111/febs.15462) |
| [6SBI](https://www.rcsb.org/structure/6SBI) | [10.2210/pdb6sbi/pdb](https://doi.org/10.2210/pdb6sbi/pdb) | [10.1042/BSR20194431](https://doi.org/10.1042/BSR20194431) |
| [6SCX](https://www.rcsb.org/structure/6SCX) | [10.2210/pdb6scx/pdb](https://doi.org/10.2210/pdb6scx/pdb) | [10.1016/j.celrep.2019.11.108](https://doi.org/10.1016/j.celrep.2019.11.108) |
| [6SEH](https://www.rcsb.org/structure/6SEH) | [10.2210/pdb6seh/pdb](https://doi.org/10.2210/pdb6seh/pdb) | [10.1093/nar/gkz842](https://doi.org/10.1093/nar/gkz842) |
| [6SEL](https://www.rcsb.org/structure/6SEL) | [10.2210/pdb6sel/pdb](https://doi.org/10.2210/pdb6sel/pdb) | [10.1107/S2052252523003810](https://doi.org/10.1107/S2052252523003810) |
| [6SH9](https://www.rcsb.org/structure/6SH9) | [10.2210/pdb6sh9/pdb](https://doi.org/10.2210/pdb6sh9/pdb) | [10.1038/s41598-019-51017-y](https://doi.org/10.1038/s41598-019-51017-y) |
| [6SMR](https://www.rcsb.org/structure/6SMR) | [10.2210/pdb6smr/pdb](https://doi.org/10.2210/pdb6smr/pdb) | [10.1038/s41598-019-56043-4](https://doi.org/10.1038/s41598-019-56043-4) |
| [6SVS](https://www.rcsb.org/structure/6SVS) | [10.2210/pdb6svs/pdb](https://doi.org/10.2210/pdb6svs/pdb) | [10.1093/nar/gkz1222](https://doi.org/10.1093/nar/gkz1222) |
| [6TPI](https://www.rcsb.org/structure/6TPI) | [10.2210/pdb6tpi/pdb](https://doi.org/10.2210/pdb6tpi/pdb) | [10.1073/pnas.2017134117](https://doi.org/10.1073/pnas.2017134117) |
| [6U2A](https://www.rcsb.org/structure/6U2A) | [10.2210/pdb6u2a/pdb](https://doi.org/10.2210/pdb6u2a/pdb) | [10.1073/pnas.2001661117](https://doi.org/10.1073/pnas.2001661117) |
| [6U4K](https://www.rcsb.org/structure/6U4K) | [10.2210/pdb6u4k/pdb](https://doi.org/10.2210/pdb6u4k/pdb) | [10.1074/jbc.RA119.010789](https://doi.org/10.1074/jbc.RA119.010789) |
| [6U4X](https://www.rcsb.org/structure/6U4X) | [10.2210/pdb6u4x/pdb](https://doi.org/10.2210/pdb6u4x/pdb) | [10.1021/acs.jmedchem.0c00225](https://doi.org/10.1021/acs.jmedchem.0c00225) |
| [6U7F](https://www.rcsb.org/structure/6U7F) | [10.2210/pdb6u7f/pdb](https://doi.org/10.2210/pdb6u7f/pdb) | [10.7554/eLife.51230](https://doi.org/10.7554/eLife.51230) |
| [6UCA](https://www.rcsb.org/structure/6UCA) | [10.2210/pdb6uca/pdb](https://doi.org/10.2210/pdb6uca/pdb) | [10.1038/s41467-019-12923-x](https://doi.org/10.1038/s41467-019-12923-x) |
| [6UKG](https://www.rcsb.org/structure/6UKG) | [10.2210/pdb6ukg/pdb](https://doi.org/10.2210/pdb6ukg/pdb) | [10.1093/nar/gkz1195](https://doi.org/10.1093/nar/gkz1195) |
| [6UM4](https://www.rcsb.org/structure/6UM4) | [10.2210/pdb6um4/pdb](https://doi.org/10.2210/pdb6um4/pdb) |  |
| [6UVZ](https://www.rcsb.org/structure/6UVZ) | [10.2210/pdb6uvz/pdb](https://doi.org/10.2210/pdb6uvz/pdb) |  |
| [6V53](https://www.rcsb.org/structure/6V53) | [10.2210/pdb6v53/pdb](https://doi.org/10.2210/pdb6v53/pdb) |  |
| [6V56](https://www.rcsb.org/structure/6V56) | [10.2210/pdb6v56/pdb](https://doi.org/10.2210/pdb6v56/pdb) |  |
| [6VBS](https://www.rcsb.org/structure/6VBS) | [10.2210/pdb6vbs/pdb](https://doi.org/10.2210/pdb6vbs/pdb) |  |
| [6VBT](https://www.rcsb.org/structure/6VBT) | [10.2210/pdb6vbt/pdb](https://doi.org/10.2210/pdb6vbt/pdb) |  |
| [6VDB](https://www.rcsb.org/structure/6VDB) | [10.2210/pdb6vdb/pdb](https://doi.org/10.2210/pdb6vdb/pdb) | [10.1038/s42003-020-01223-6](https://doi.org/10.1038/s42003-020-01223-6) |
| [6VIP](https://www.rcsb.org/structure/6VIP) | [10.2210/pdb6vip/pdb](https://doi.org/10.2210/pdb6vip/pdb) |  |
| [6VZD](https://www.rcsb.org/structure/6VZD) | [10.2210/pdb6vzd/pdb](https://doi.org/10.2210/pdb6vzd/pdb) | [10.1016/j.molcel.2020.10.042](https://doi.org/10.1016/j.molcel.2020.10.042) |
| [6VZQ](https://www.rcsb.org/structure/6VZQ) | [10.2210/pdb6vzq/pdb](https://doi.org/10.2210/pdb6vzq/pdb) | [10.1038/s41594-020-0462-0](https://doi.org/10.1038/s41594-020-0462-0) |
| [6VZW](https://www.rcsb.org/structure/6VZW) | [10.2210/pdb6vzw/pdb](https://doi.org/10.2210/pdb6vzw/pdb) | [10.1038/s41594-020-0462-0](https://doi.org/10.1038/s41594-020-0462-0) |
| [6W4B](https://www.rcsb.org/structure/6W4B) | [10.2210/pdb6w4b/pdb](https://doi.org/10.2210/pdb6w4b/pdb) |  |
| [6WAU](https://www.rcsb.org/structure/6WAU) | [10.2210/pdb6wau/pdb](https://doi.org/10.2210/pdb6wau/pdb) | [10.7554/eLife.58675](https://doi.org/10.7554/eLife.58675) |
| [6WLX](https://www.rcsb.org/structure/6WLX) | [10.2210/pdb6wlx/pdb](https://doi.org/10.2210/pdb6wlx/pdb) | [10.1016/j.jsb.2020.107553](https://doi.org/10.1016/j.jsb.2020.107553) |
| [6WLY](https://www.rcsb.org/structure/6WLY) | [10.2210/pdb6wly/pdb](https://doi.org/10.2210/pdb6wly/pdb) | [10.1016/j.jsb.2020.107553](https://doi.org/10.1016/j.jsb.2020.107553) |
| [6WZQ](https://www.rcsb.org/structure/6WZQ) | [10.2210/pdb6wzq/pdb](https://doi.org/10.2210/pdb6wzq/pdb) | [10.1002/pro.3909](https://doi.org/10.1002/pro.3909) |
| [6X45](https://www.rcsb.org/structure/6X45) | [10.2210/pdb6x45/pdb](https://doi.org/10.2210/pdb6x45/pdb) |  |
| [6XKB](https://www.rcsb.org/structure/6XKB) | [10.2210/pdb6xkb/pdb](https://doi.org/10.2210/pdb6xkb/pdb) | [10.1002/1873-3468.14256](https://doi.org/10.1002/1873-3468.14256) |
| [6Y28](https://www.rcsb.org/structure/6Y28) | [10.2210/pdb6y28/pdb](https://doi.org/10.2210/pdb6y28/pdb) |  |
| [6YJP](https://www.rcsb.org/structure/6YJP) | [10.2210/pdb6yjp/pdb](https://doi.org/10.2210/pdb6yjp/pdb) | [10.3390/cancers12071998](https://doi.org/10.3390/cancers12071998) |
| [6Z5F](https://www.rcsb.org/structure/6Z5F) | [10.2210/pdb6z5f/pdb](https://doi.org/10.2210/pdb6z5f/pdb) | [10.1107/S2059798320013819](https://doi.org/10.1107/S2059798320013819) |
| [6Z7R](https://www.rcsb.org/structure/6Z7R) | [10.2210/pdb6z7r/pdb](https://doi.org/10.2210/pdb6z7r/pdb) | [10.1007/s00775-020-01814-y](https://doi.org/10.1007/s00775-020-01814-y) |
| [6Z8J](https://www.rcsb.org/structure/6Z8J) | [10.2210/pdb6z8j/pdb](https://doi.org/10.2210/pdb6z8j/pdb) | [10.1007/s00775-020-01814-y](https://doi.org/10.1007/s00775-020-01814-y) |
| [6Z8M](https://www.rcsb.org/structure/6Z8M) | [10.2210/pdb6z8m/pdb](https://doi.org/10.2210/pdb6z8m/pdb) | [10.1007/s00775-020-01814-y](https://doi.org/10.1007/s00775-020-01814-y) |
| [6Z9O](https://www.rcsb.org/structure/6Z9O) | [10.2210/pdb6z9o/pdb](https://doi.org/10.2210/pdb6z9o/pdb) | [10.1007/s00775-020-01814-y](https://doi.org/10.1007/s00775-020-01814-y) |
| [6ZA1](https://www.rcsb.org/structure/6ZA1) | [10.2210/pdb6za1/pdb](https://doi.org/10.2210/pdb6za1/pdb) | [10.1007/s00775-020-01814-y](https://doi.org/10.1007/s00775-020-01814-y) |
| [6ZJ1](https://www.rcsb.org/structure/6ZJ1) | [10.2210/pdb6zj1/pdb](https://doi.org/10.2210/pdb6zj1/pdb) | [10.1073/pnas.2013620117](https://doi.org/10.1073/pnas.2013620117) |
| [6ZRW](https://www.rcsb.org/structure/6ZRW) | [10.2210/pdb6zrw/pdb](https://doi.org/10.2210/pdb6zrw/pdb) | [10.1093/glycob/cwac020](https://doi.org/10.1093/glycob/cwac020) |
| [7AO4](https://www.rcsb.org/structure/7AO4) | [10.2210/pdb7ao4/pdb](https://doi.org/10.2210/pdb7ao4/pdb) | [10.1021/jacs.0c11348](https://doi.org/10.1021/jacs.0c11348) |
| [7AR4](https://www.rcsb.org/structure/7AR4) | [10.2210/pdb7ar4/pdb](https://doi.org/10.2210/pdb7ar4/pdb) | [10.1002/anie.202102082](https://doi.org/10.1002/anie.202102082) |
| [7BBP](https://www.rcsb.org/structure/7BBP) | [10.2210/pdb7bbp/pdb](https://doi.org/10.2210/pdb7bbp/pdb) |  |
| [7BBS](https://www.rcsb.org/structure/7BBS) | [10.2210/pdb7bbs/pdb](https://doi.org/10.2210/pdb7bbs/pdb) |  |
| [7BGN](https://www.rcsb.org/structure/7BGN) | [10.2210/pdb7bgn/pdb](https://doi.org/10.2210/pdb7bgn/pdb) | [10.1038/s41598-021-88920-2](https://doi.org/10.1038/s41598-021-88920-2) |
| [7BHE](https://www.rcsb.org/structure/7BHE) | [10.2210/pdb7bhe/pdb](https://doi.org/10.2210/pdb7bhe/pdb) | [10.1107/S2053230X21006002](https://doi.org/10.1107/S2053230X21006002) |
| [7BHF](https://www.rcsb.org/structure/7BHF) | [10.2210/pdb7bhf/pdb](https://doi.org/10.2210/pdb7bhf/pdb) | [10.1107/S2053230X21006002](https://doi.org/10.1107/S2053230X21006002) |
| [7BQ6](https://www.rcsb.org/structure/7BQ6) | [10.2210/pdb7bq6/pdb](https://doi.org/10.2210/pdb7bq6/pdb) | [10.1016/j.bbrc.2023.04.034](https://doi.org/10.1016/j.bbrc.2023.04.034) |
| [7BVT](https://www.rcsb.org/structure/7BVT) | [10.2210/pdb7bvt/pdb](https://doi.org/10.2210/pdb7bvt/pdb) | [10.1371/journal.pone.0241912](https://doi.org/10.1371/journal.pone.0241912) |
| [7BWH](https://www.rcsb.org/structure/7BWH) | [10.2210/pdb7bwh/pdb](https://doi.org/10.2210/pdb7bwh/pdb) | [10.1002/pro.3896](https://doi.org/10.1002/pro.3896) |
| [7BZK](https://www.rcsb.org/structure/7BZK) | [10.2210/pdb7bzk/pdb](https://doi.org/10.2210/pdb7bzk/pdb) | [10.1002/pro.3964](https://doi.org/10.1002/pro.3964) |
| [7C5V](https://www.rcsb.org/structure/7C5V) | [10.2210/pdb7c5v/pdb](https://doi.org/10.2210/pdb7c5v/pdb) | [10.1186/s12915-021-01039-8](https://doi.org/10.1186/s12915-021-01039-8) |
| [7C5W](https://www.rcsb.org/structure/7C5W) | [10.2210/pdb7c5w/pdb](https://doi.org/10.2210/pdb7c5w/pdb) | [10.1186/s12915-021-01039-8](https://doi.org/10.1186/s12915-021-01039-8) |
| [7C5X](https://www.rcsb.org/structure/7C5X) | [10.2210/pdb7c5x/pdb](https://doi.org/10.2210/pdb7c5x/pdb) | [10.1186/s12915-021-01039-8](https://doi.org/10.1186/s12915-021-01039-8) |
| [7C5Y](https://www.rcsb.org/structure/7C5Y) | [10.2210/pdb7c5y/pdb](https://doi.org/10.2210/pdb7c5y/pdb) | [10.1186/s12915-021-01039-8](https://doi.org/10.1186/s12915-021-01039-8) |
| [7C65](https://www.rcsb.org/structure/7C65) | [10.2210/pdb7c65/pdb](https://doi.org/10.2210/pdb7c65/pdb) | [10.1002/pro.3964](https://doi.org/10.1002/pro.3964) |
| [7CCZ](https://www.rcsb.org/structure/7CCZ) | [10.2210/pdb7ccz/pdb](https://doi.org/10.2210/pdb7ccz/pdb) | [10.1042/BCJ20200996](https://doi.org/10.1042/BCJ20200996) |
| [7CD0](https://www.rcsb.org/structure/7CD0) | [10.2210/pdb7cd0/pdb](https://doi.org/10.2210/pdb7cd0/pdb) | [10.1042/BCJ20200996](https://doi.org/10.1042/BCJ20200996) |
| [7CEA](https://www.rcsb.org/structure/7CEA) | [10.2210/pdb7cea/pdb](https://doi.org/10.2210/pdb7cea/pdb) | [10.1038/s41467-021-24184-8](https://doi.org/10.1038/s41467-021-24184-8) |
| [7CM1](https://www.rcsb.org/structure/7CM1) | [10.2210/pdb7cm1/pdb](https://doi.org/10.2210/pdb7cm1/pdb) | [10.1107/S2059798320011869](https://doi.org/10.1107/S2059798320011869) |
| [7CZ9](https://www.rcsb.org/structure/7CZ9) | [10.2210/pdb7cz9/pdb](https://doi.org/10.2210/pdb7cz9/pdb) | [10.1038/s41467-021-25679-0](https://doi.org/10.1038/s41467-021-25679-0) |
| [7D6Q](https://www.rcsb.org/structure/7D6Q) | [10.2210/pdb7d6q/pdb](https://doi.org/10.2210/pdb7d6q/pdb) | [10.1038/s42003-021-02068-3](https://doi.org/10.1038/s42003-021-02068-3) |
| [7D6R](https://www.rcsb.org/structure/7D6R) | [10.2210/pdb7d6r/pdb](https://doi.org/10.2210/pdb7d6r/pdb) | [10.1038/s42003-021-02068-3](https://doi.org/10.1038/s42003-021-02068-3) |
| [7DBU](https://www.rcsb.org/structure/7DBU) | [10.2210/pdb7dbu/pdb](https://doi.org/10.2210/pdb7dbu/pdb) | [10.1186/s12864-022-08642-1](https://doi.org/10.1186/s12864-022-08642-1) |
| [7DF2](https://www.rcsb.org/structure/7DF2) | [10.2210/pdb7df2/pdb](https://doi.org/10.2210/pdb7df2/pdb) | [10.1002/pro.4002](https://doi.org/10.1002/pro.4002) |
| [7DVE](https://www.rcsb.org/structure/7DVE) | [10.2210/pdb7dve/pdb](https://doi.org/10.2210/pdb7dve/pdb) | [10.1073/pnas.2106580118](https://doi.org/10.1073/pnas.2106580118) |
| [7E18](https://www.rcsb.org/structure/7E18) | [10.2210/pdb7e18/pdb](https://doi.org/10.2210/pdb7e18/pdb) | [10.1021/acs.jmedchem.1c00665](https://doi.org/10.1021/acs.jmedchem.1c00665) |
| [7E19](https://www.rcsb.org/structure/7E19) | [10.2210/pdb7e19/pdb](https://doi.org/10.2210/pdb7e19/pdb) | [10.1021/acs.jmedchem.1c00665](https://doi.org/10.1021/acs.jmedchem.1c00665) |
| [7ESR](https://www.rcsb.org/structure/7ESR) | [10.2210/pdb7esr/pdb](https://doi.org/10.2210/pdb7esr/pdb) | [10.1038/s41586-022-04490-x](https://doi.org/10.1038/s41586-022-04490-x) |
| [7EXU](https://www.rcsb.org/structure/7EXU) | [10.2210/pdb7exu/pdb](https://doi.org/10.2210/pdb7exu/pdb) | [10.1093/glycob/cwab103](https://doi.org/10.1093/glycob/cwab103) |
| [7JYA](https://www.rcsb.org/structure/7JYA) | [10.2210/pdb7jya/pdb](https://doi.org/10.2210/pdb7jya/pdb) | [10.1038/s41589-020-00703-4](https://doi.org/10.1038/s41589-020-00703-4) |
| [7K86](https://www.rcsb.org/structure/7K86) | [10.2210/pdb7k86/pdb](https://doi.org/10.2210/pdb7k86/pdb) |  |
| [7KDS](https://www.rcsb.org/structure/7KDS) | [10.2210/pdb7kds/pdb](https://doi.org/10.2210/pdb7kds/pdb) |  |
| [7KMJ](https://www.rcsb.org/structure/7KMJ) | [10.2210/pdb7kmj/pdb](https://doi.org/10.2210/pdb7kmj/pdb) | [10.1038/s41467-022-30509-y](https://doi.org/10.1038/s41467-022-30509-y) |
| [7KNO](https://www.rcsb.org/structure/7KNO) | [10.2210/pdb7kno/pdb](https://doi.org/10.2210/pdb7kno/pdb) |  |
| [7KYW](https://www.rcsb.org/structure/7KYW) | [10.2210/pdb7kyw/pdb](https://doi.org/10.2210/pdb7kyw/pdb) | [10.18388/abp.2020_5587](https://doi.org/10.18388/abp.2020_5587) |
| [7KYX](https://www.rcsb.org/structure/7KYX) | [10.2210/pdb7kyx/pdb](https://doi.org/10.2210/pdb7kyx/pdb) |  |
| [7L6R](https://www.rcsb.org/structure/7L6R) | [10.2210/pdb7l6r/pdb](https://doi.org/10.2210/pdb7l6r/pdb) | [10.1126/scisignal.abh2071](https://doi.org/10.1126/scisignal.abh2071) |
| [7L6T](https://www.rcsb.org/structure/7L6T) | [10.2210/pdb7l6t/pdb](https://doi.org/10.2210/pdb7l6t/pdb) | [10.1126/scisignal.abh2071](https://doi.org/10.1126/scisignal.abh2071) |
| [7L9C](https://www.rcsb.org/structure/7L9C) | [10.2210/pdb7l9c/pdb](https://doi.org/10.2210/pdb7l9c/pdb) | [10.1002/pro.4047](https://doi.org/10.1002/pro.4047) |
| [7L9R](https://www.rcsb.org/structure/7L9R) | [10.2210/pdb7l9r/pdb](https://doi.org/10.2210/pdb7l9r/pdb) |  |
| [7LCM](https://www.rcsb.org/structure/7LCM) | [10.2210/pdb7lcm/pdb](https://doi.org/10.2210/pdb7lcm/pdb) | [10.1002/pro.4047](https://doi.org/10.1002/pro.4047) |
| [7LGP](https://www.rcsb.org/structure/7LGP) | [10.2210/pdb7lgp/pdb](https://doi.org/10.2210/pdb7lgp/pdb) |  |
| [7LZ9](https://www.rcsb.org/structure/7LZ9) | [10.2210/pdb7lz9/pdb](https://doi.org/10.2210/pdb7lz9/pdb) | [10.1107/S2059798321006288](https://doi.org/10.1107/S2059798321006288) |
| [7LZA](https://www.rcsb.org/structure/7LZA) | [10.2210/pdb7lza/pdb](https://doi.org/10.2210/pdb7lza/pdb) | [10.1107/S2059798321006288](https://doi.org/10.1107/S2059798321006288) |
| [7M3X](https://www.rcsb.org/structure/7M3X) | [10.2210/pdb7m3x/pdb](https://doi.org/10.2210/pdb7m3x/pdb) |  |
| [7MDC](https://www.rcsb.org/structure/7MDC) | [10.2210/pdb7mdc/pdb](https://doi.org/10.2210/pdb7mdc/pdb) | [10.1038/s41589-022-01147-8](https://doi.org/10.1038/s41589-022-01147-8) |
| [7MDN](https://www.rcsb.org/structure/7MDN) | [10.2210/pdb7mdn/pdb](https://doi.org/10.2210/pdb7mdn/pdb) | [10.1038/s41589-021-00898-0](https://doi.org/10.1038/s41589-021-00898-0) |
| [7MHF](https://www.rcsb.org/structure/7MHF) | [10.2210/pdb7mhf/pdb](https://doi.org/10.2210/pdb7mhf/pdb) | [10.1107/S2052252522007497](https://doi.org/10.1107/S2052252522007497) |
| [7MHG](https://www.rcsb.org/structure/7MHG) | [10.2210/pdb7mhg/pdb](https://doi.org/10.2210/pdb7mhg/pdb) | [10.1107/S2052252522007497](https://doi.org/10.1107/S2052252522007497) |
| [7MHH](https://www.rcsb.org/structure/7MHH) | [10.2210/pdb7mhh/pdb](https://doi.org/10.2210/pdb7mhh/pdb) | [10.1107/S2052252522007497](https://doi.org/10.1107/S2052252522007497) |
| [7MHI](https://www.rcsb.org/structure/7MHI) | [10.2210/pdb7mhi/pdb](https://doi.org/10.2210/pdb7mhi/pdb) | [10.1107/S2052252522007497](https://doi.org/10.1107/S2052252522007497) |
| [7MHJ](https://www.rcsb.org/structure/7MHJ) | [10.2210/pdb7mhj/pdb](https://doi.org/10.2210/pdb7mhj/pdb) | [10.1107/S2052252522007497](https://doi.org/10.1107/S2052252522007497) |
| [7MHK](https://www.rcsb.org/structure/7MHK) | [10.2210/pdb7mhk/pdb](https://doi.org/10.2210/pdb7mhk/pdb) | [10.1107/S2052252522007497](https://doi.org/10.1107/S2052252522007497) |
| [7MJB](https://www.rcsb.org/structure/7MJB) | [10.2210/pdb7mjb/pdb](https://doi.org/10.2210/pdb7mjb/pdb) |  |
| [7MS7](https://www.rcsb.org/structure/7MS7) | [10.2210/pdb7ms7/pdb](https://doi.org/10.2210/pdb7ms7/pdb) | [10.1021/acs.jmedchem.1c00889](https://doi.org/10.1021/acs.jmedchem.1c00889) |
| [7N0R](https://www.rcsb.org/structure/7N0R) | [10.2210/pdb7n0r/pdb](https://doi.org/10.2210/pdb7n0r/pdb) | [10.3389/fimmu.2021.719037](https://doi.org/10.3389/fimmu.2021.719037) |
| [7N1M](https://www.rcsb.org/structure/7N1M) | [10.2210/pdb7n1m/pdb](https://doi.org/10.2210/pdb7n1m/pdb) | [10.1128/aac.00985-22](https://doi.org/10.1128/aac.00985-22) |
| [7N27](https://www.rcsb.org/structure/7N27) | [10.2210/pdb7n27/pdb](https://doi.org/10.2210/pdb7n27/pdb) |  |
| [7NH4](https://www.rcsb.org/structure/7NH4) | [10.2210/pdb7nh4/pdb](https://doi.org/10.2210/pdb7nh4/pdb) | [10.1038/s41467-021-25512-8](https://doi.org/10.1038/s41467-021-25512-8) |
| [7NH5](https://www.rcsb.org/structure/7NH5) | [10.2210/pdb7nh5/pdb](https://doi.org/10.2210/pdb7nh5/pdb) | [10.1038/s41467-021-25512-8](https://doi.org/10.1038/s41467-021-25512-8) |
| [7O0H](https://www.rcsb.org/structure/7O0H) | [10.2210/pdb7o0h/pdb](https://doi.org/10.2210/pdb7o0h/pdb) | [10.1128/JVI.00848-21](https://doi.org/10.1128/JVI.00848-21) |
| [7ORU](https://www.rcsb.org/structure/7ORU) | [10.2210/pdb7oru/pdb](https://doi.org/10.2210/pdb7oru/pdb) | [10.1039/d1cb00135c](https://doi.org/10.1039/d1cb00135c) |
| [7ORV](https://www.rcsb.org/structure/7ORV) | [10.2210/pdb7orv/pdb](https://doi.org/10.2210/pdb7orv/pdb) | [10.1039/d1cb00135c](https://doi.org/10.1039/d1cb00135c) |
| [7ORW](https://www.rcsb.org/structure/7ORW) | [10.2210/pdb7orw/pdb](https://doi.org/10.2210/pdb7orw/pdb) | [10.1039/d1cb00135c](https://doi.org/10.1039/d1cb00135c) |
| [7OVP](https://www.rcsb.org/structure/7OVP) | [10.2210/pdb7ovp/pdb](https://doi.org/10.2210/pdb7ovp/pdb) | [10.1038/s41467-022-30358-9](https://doi.org/10.1038/s41467-022-30358-9) |
| [7P4F](https://www.rcsb.org/structure/7P4F) | [10.2210/pdb7p4f/pdb](https://doi.org/10.2210/pdb7p4f/pdb) | [10.1021/acsmedchemlett.2c00001](https://doi.org/10.1021/acsmedchemlett.2c00001) |
| [7PD5](https://www.rcsb.org/structure/7PD5) | [10.2210/pdb7pd5/pdb](https://doi.org/10.2210/pdb7pd5/pdb) |  |
| [7PWP](https://www.rcsb.org/structure/7PWP) | [10.2210/pdb7pwp/pdb](https://doi.org/10.2210/pdb7pwp/pdb) | [10.1016/j.ejmech.2022.114362](https://doi.org/10.1016/j.ejmech.2022.114362) |
| [7PWU](https://www.rcsb.org/structure/7PWU) | [10.2210/pdb7pwu/pdb](https://doi.org/10.2210/pdb7pwu/pdb) | [10.1016/j.ejmech.2022.114362](https://doi.org/10.1016/j.ejmech.2022.114362) |
| [7PWW](https://www.rcsb.org/structure/7PWW) | [10.2210/pdb7pww/pdb](https://doi.org/10.2210/pdb7pww/pdb) | [10.1016/j.ejmech.2022.114362](https://doi.org/10.1016/j.ejmech.2022.114362) |
| [7QB6](https://www.rcsb.org/structure/7QB6) | [10.2210/pdb7qb6/pdb](https://doi.org/10.2210/pdb7qb6/pdb) | [10.1016/j.freeradbiomed.2023.01.022](https://doi.org/10.1016/j.freeradbiomed.2023.01.022) |
| [7QNP](https://www.rcsb.org/structure/7QNP) | [10.2210/pdb7qnp/pdb](https://doi.org/10.2210/pdb7qnp/pdb) | [10.1021/acs.biochem.2c00083](https://doi.org/10.1021/acs.biochem.2c00083) |
| [7QOQ](https://www.rcsb.org/structure/7QOQ) | [10.2210/pdb7qoq/pdb](https://doi.org/10.2210/pdb7qoq/pdb) |  |
| [7QSA](https://www.rcsb.org/structure/7QSA) | [10.2210/pdb7qsa/pdb](https://doi.org/10.2210/pdb7qsa/pdb) | [10.1042/BCJ20220037](https://doi.org/10.1042/BCJ20220037) |
| [7QT8](https://www.rcsb.org/structure/7QT8) | [10.2210/pdb7qt8/pdb](https://doi.org/10.2210/pdb7qt8/pdb) | [10.1107/S2059798322004399](https://doi.org/10.1107/S2059798322004399) |
| [7QY6](https://www.rcsb.org/structure/7QY6) | [10.2210/pdb7qy6/pdb](https://doi.org/10.2210/pdb7qy6/pdb) | [10.1107/S2059798322005691](https://doi.org/10.1107/S2059798322005691) |
| [7QYM](https://www.rcsb.org/structure/7QYM) | [10.2210/pdb7qym/pdb](https://doi.org/10.2210/pdb7qym/pdb) | [10.1107/S2059798322005691](https://doi.org/10.1107/S2059798322005691) |
| [7QYX](https://www.rcsb.org/structure/7QYX) | [10.2210/pdb7qyx/pdb](https://doi.org/10.2210/pdb7qyx/pdb) | [10.1107/S2059798322005691](https://doi.org/10.1107/S2059798322005691) |
| [7R07](https://www.rcsb.org/structure/7R07) | [10.2210/pdb7r07/pdb](https://doi.org/10.2210/pdb7r07/pdb) | [10.1093/nar/gkac772](https://doi.org/10.1093/nar/gkac772) |
| [7R0K](https://www.rcsb.org/structure/7R0K) | [10.2210/pdb7r0k/pdb](https://doi.org/10.2210/pdb7r0k/pdb) | [10.1107/S2059798322009895](https://doi.org/10.1107/S2059798322009895) |
| [7R0T](https://www.rcsb.org/structure/7R0T) | [10.2210/pdb7r0t/pdb](https://doi.org/10.2210/pdb7r0t/pdb) | [10.1107/S2059798322009895](https://doi.org/10.1107/S2059798322009895) |
| [7R59](https://www.rcsb.org/structure/7R59) | [10.2210/pdb7r59/pdb](https://doi.org/10.2210/pdb7r59/pdb) | [10.1021/acs.jmedchem.2c01460](https://doi.org/10.1021/acs.jmedchem.2c01460) |
| [7R7J](https://www.rcsb.org/structure/7R7J) | [10.2210/pdb7r7j/pdb](https://doi.org/10.2210/pdb7r7j/pdb) | [10.1371/journal.pone.0266031](https://doi.org/10.1371/journal.pone.0266031) |
| [7R98](https://www.rcsb.org/structure/7R98) | [10.2210/pdb7r98/pdb](https://doi.org/10.2210/pdb7r98/pdb) | [10.3389/fimmu.2021.719037](https://doi.org/10.3389/fimmu.2021.719037) |
| [7RA9](https://www.rcsb.org/structure/7RA9) | [10.2210/pdb7ra9/pdb](https://doi.org/10.2210/pdb7ra9/pdb) | [10.1073/pnas.2117401119](https://doi.org/10.1073/pnas.2117401119) |
| [7RIZ](https://www.rcsb.org/structure/7RIZ) | [10.2210/pdb7riz/pdb](https://doi.org/10.2210/pdb7riz/pdb) | [10.1016/j.jbc.2022.102782](https://doi.org/10.1016/j.jbc.2022.102782) |
| [7RJJ](https://www.rcsb.org/structure/7RJJ) | [10.2210/pdb7rjj/pdb](https://doi.org/10.2210/pdb7rjj/pdb) | [10.1128/mra.01013-22](https://doi.org/10.1128/mra.01013-22) |
| [7RJZ](https://www.rcsb.org/structure/7RJZ) | [10.2210/pdb7rjz/pdb](https://doi.org/10.2210/pdb7rjz/pdb) | [10.1016/j.ijbiomac.2021.09.083](https://doi.org/10.1016/j.ijbiomac.2021.09.083) |
| [7RKB](https://www.rcsb.org/structure/7RKB) | [10.2210/pdb7rkb/pdb](https://doi.org/10.2210/pdb7rkb/pdb) | [10.1073/pnas.2319903121](https://doi.org/10.1073/pnas.2319903121) |
| [7ROX](https://www.rcsb.org/structure/7ROX) | [10.2210/pdb7rox/pdb](https://doi.org/10.2210/pdb7rox/pdb) | [10.1016/j.biochi.2022.10.011](https://doi.org/10.1016/j.biochi.2022.10.011) |
| [7S2R](https://www.rcsb.org/structure/7S2R) | [10.2210/pdb7s2r/pdb](https://doi.org/10.2210/pdb7s2r/pdb) | [10.1016/j.cell.2022.02.025](https://doi.org/10.1016/j.cell.2022.02.025) |
| [7S46](https://www.rcsb.org/structure/7S46) | [10.2210/pdb7s46/pdb](https://doi.org/10.2210/pdb7s46/pdb) | [10.1038/s42003-022-04157-3](https://doi.org/10.1038/s42003-022-04157-3) |
| [7S48](https://www.rcsb.org/structure/7S48) | [10.2210/pdb7s48/pdb](https://doi.org/10.2210/pdb7s48/pdb) | [10.1038/s42003-022-04157-3](https://doi.org/10.1038/s42003-022-04157-3) |
| [7S87](https://www.rcsb.org/structure/7S87) | [10.2210/pdb7s87/pdb](https://doi.org/10.2210/pdb7s87/pdb) |  |
| [7SGW](https://www.rcsb.org/structure/7SGW) | [10.2210/pdb7sgw/pdb](https://doi.org/10.2210/pdb7sgw/pdb) |  |
| [7SLZ](https://www.rcsb.org/structure/7SLZ) | [10.2210/pdb7slz/pdb](https://doi.org/10.2210/pdb7slz/pdb) |  |
| [7SY9](https://www.rcsb.org/structure/7SY9) | [10.2210/pdb7sy9/pdb](https://doi.org/10.2210/pdb7sy9/pdb) |  |
| [7T1Q](https://www.rcsb.org/structure/7T1Q) | [10.2210/pdb7t1q/pdb](https://doi.org/10.2210/pdb7t1q/pdb) | [10.1021/acsomega.3c08231](https://doi.org/10.1021/acsomega.3c08231) |
| [7T24](https://www.rcsb.org/structure/7T24) | [10.2210/pdb7t24/pdb](https://doi.org/10.2210/pdb7t24/pdb) |  |
| [7T5V](https://www.rcsb.org/structure/7T5V) | [10.2210/pdb7t5v/pdb](https://doi.org/10.2210/pdb7t5v/pdb) | [10.15252/embj.2022111540](https://doi.org/10.15252/embj.2022111540) |
| [7TM9](https://www.rcsb.org/structure/7TM9) | [10.2210/pdb7tm9/pdb](https://doi.org/10.2210/pdb7tm9/pdb) |  |
| [7TPB](https://www.rcsb.org/structure/7TPB) | [10.2210/pdb7tpb/pdb](https://doi.org/10.2210/pdb7tpb/pdb) | [10.1038/s41467-022-32541-4](https://doi.org/10.1038/s41467-022-32541-4) |
| [7TSQ](https://www.rcsb.org/structure/7TSQ) | [10.2210/pdb7tsq/pdb](https://doi.org/10.2210/pdb7tsq/pdb) | [10.1038/s41586-022-05647-4](https://doi.org/10.1038/s41586-022-05647-4) |
| [7TSX](https://www.rcsb.org/structure/7TSX) | [10.2210/pdb7tsx/pdb](https://doi.org/10.2210/pdb7tsx/pdb) | [10.1038/s41586-022-05647-4](https://doi.org/10.1038/s41586-022-05647-4) |
| [7U0M](https://www.rcsb.org/structure/7U0M) | [10.2210/pdb7u0m/pdb](https://doi.org/10.2210/pdb7u0m/pdb) | [10.1021/acsinfecdis.2c00314](https://doi.org/10.1021/acsinfecdis.2c00314) |
| [7U0O](https://www.rcsb.org/structure/7U0O) | [10.2210/pdb7u0o/pdb](https://doi.org/10.2210/pdb7u0o/pdb) | [10.1128/aac.01607-22](https://doi.org/10.1128/aac.01607-22) |
| [7U0U](https://www.rcsb.org/structure/7U0U) | [10.2210/pdb7u0u/pdb](https://doi.org/10.2210/pdb7u0u/pdb) | [10.1128/mbio.01049-22](https://doi.org/10.1128/mbio.01049-22) |
| [7UDI](https://www.rcsb.org/structure/7UDI) | [10.2210/pdb7udi/pdb](https://doi.org/10.2210/pdb7udi/pdb) | [10.1093/nar/gkae635](https://doi.org/10.1093/nar/gkae635) |
| [7UFV](https://www.rcsb.org/structure/7UFV) | [10.2210/pdb7ufv/pdb](https://doi.org/10.2210/pdb7ufv/pdb) | [10.1021/acs.jmedchem.2c02132](https://doi.org/10.1021/acs.jmedchem.2c02132) |
| [7ULT](https://www.rcsb.org/structure/7ULT) | [10.2210/pdb7ult/pdb](https://doi.org/10.2210/pdb7ult/pdb) | [10.1021/acsmedchemlett.5c00510](https://doi.org/10.1021/acsmedchemlett.5c00510) |
| [7UNO](https://www.rcsb.org/structure/7UNO) | [10.2210/pdb7uno/pdb](https://doi.org/10.2210/pdb7uno/pdb) |  |
| [7V0J](https://www.rcsb.org/structure/7V0J) | [10.2210/pdb7v0j/pdb](https://doi.org/10.2210/pdb7v0j/pdb) | [10.1016/j.jbc.2023.104655](https://doi.org/10.1016/j.jbc.2023.104655) |
| [7VF3](https://www.rcsb.org/structure/7VF3) | [10.2210/pdb7vf3/pdb](https://doi.org/10.2210/pdb7vf3/pdb) | [10.1016/j.str.2022.07.008](https://doi.org/10.1016/j.str.2022.07.008) |
| [7VTI](https://www.rcsb.org/structure/7VTI) | [10.2210/pdb7vti/pdb](https://doi.org/10.2210/pdb7vti/pdb) | [10.1016/j.molcel.2022.08.001](https://doi.org/10.1016/j.molcel.2022.08.001) |
| [7WAB](https://www.rcsb.org/structure/7WAB) | [10.2210/pdb7wab/pdb](https://doi.org/10.2210/pdb7wab/pdb) | [10.1016/j.bbrc.2021.12.114](https://doi.org/10.1016/j.bbrc.2021.12.114) |
| [7WDA](https://www.rcsb.org/structure/7WDA) | [10.2210/pdb7wda/pdb](https://doi.org/10.2210/pdb7wda/pdb) | [10.1107/S2059798322005290](https://doi.org/10.1107/S2059798322005290) |
| [7WDT](https://www.rcsb.org/structure/7WDT) | [10.2210/pdb7wdt/pdb](https://doi.org/10.2210/pdb7wdt/pdb) | [10.1038/s41589-023-01272-y](https://doi.org/10.1038/s41589-023-01272-y) |
| [7WEZ](https://www.rcsb.org/structure/7WEZ) | [10.2210/pdb7wez/pdb](https://doi.org/10.2210/pdb7wez/pdb) |  |
| [7XJC](https://www.rcsb.org/structure/7XJC) | [10.2210/pdb7xjc/pdb](https://doi.org/10.2210/pdb7xjc/pdb) | [10.1038/s42003-023-04554-2](https://doi.org/10.1038/s42003-023-04554-2) |
| [7XJD](https://www.rcsb.org/structure/7XJD) | [10.2210/pdb7xjd/pdb](https://doi.org/10.2210/pdb7xjd/pdb) | [10.1038/s42003-023-04554-2](https://doi.org/10.1038/s42003-023-04554-2) |
| [7XRC](https://www.rcsb.org/structure/7XRC) | [10.2210/pdb7xrc/pdb](https://doi.org/10.2210/pdb7xrc/pdb) | [10.1093/nar/gkac1262](https://doi.org/10.1093/nar/gkac1262) |
| [7Z0R](https://www.rcsb.org/structure/7Z0R) | [10.2210/pdb7z0r/pdb](https://doi.org/10.2210/pdb7z0r/pdb) | [10.1016/j.ijbiomac.2022.05.186](https://doi.org/10.1016/j.ijbiomac.2022.05.186) |
| [7Z0U](https://www.rcsb.org/structure/7Z0U) | [10.2210/pdb7z0u/pdb](https://doi.org/10.2210/pdb7z0u/pdb) | [10.1016/j.ijbiomac.2022.05.186](https://doi.org/10.1016/j.ijbiomac.2022.05.186) |
| [7Z1Y](https://www.rcsb.org/structure/7Z1Y) | [10.2210/pdb7z1y/pdb](https://doi.org/10.2210/pdb7z1y/pdb) | [10.1021/acs.jmedchem.2c01460](https://doi.org/10.1021/acs.jmedchem.2c01460) |
| [7Z36](https://www.rcsb.org/structure/7Z36) | [10.2210/pdb7z36/pdb](https://doi.org/10.2210/pdb7z36/pdb) | [10.15252/embj.2022111179](https://doi.org/10.15252/embj.2022111179) |
| [7Z41](https://www.rcsb.org/structure/7Z41) | [10.2210/pdb7z41/pdb](https://doi.org/10.2210/pdb7z41/pdb) | [10.1021/acs.jmedchem.2c01460](https://doi.org/10.1021/acs.jmedchem.2c01460) |
| [7Z7U](https://www.rcsb.org/structure/7Z7U) | [10.2210/pdb7z7u/pdb](https://doi.org/10.2210/pdb7z7u/pdb) | [10.1107/S2059798323004679](https://doi.org/10.1107/S2059798323004679) |
| [7Z8Y](https://www.rcsb.org/structure/7Z8Y) | [10.2210/pdb7z8y/pdb](https://doi.org/10.2210/pdb7z8y/pdb) | [10.1038/s42003-024-05794-6](https://doi.org/10.1038/s42003-024-05794-6) |
| [7Z8Z](https://www.rcsb.org/structure/7Z8Z) | [10.2210/pdb7z8z/pdb](https://doi.org/10.2210/pdb7z8z/pdb) | [10.1038/s41467-024-50920-x](https://doi.org/10.1038/s41467-024-50920-x) |
| [7ZD7](https://www.rcsb.org/structure/7ZD7) | [10.2210/pdb7zd7/pdb](https://doi.org/10.2210/pdb7zd7/pdb) | [10.1107/S2059798322005605](https://doi.org/10.1107/S2059798322005605) |
| [7ZD8](https://www.rcsb.org/structure/7ZD8) | [10.2210/pdb7zd8/pdb](https://doi.org/10.2210/pdb7zd8/pdb) | [10.1107/S2059798322005605](https://doi.org/10.1107/S2059798322005605) |
| [7ZD9](https://www.rcsb.org/structure/7ZD9) | [10.2210/pdb7zd9/pdb](https://doi.org/10.2210/pdb7zd9/pdb) | [10.1107/S2059798322005605](https://doi.org/10.1107/S2059798322005605) |
| [8A19](https://www.rcsb.org/structure/8A19) | [10.2210/pdb8a19/pdb](https://doi.org/10.2210/pdb8a19/pdb) | [10.1107/S2059798322010762](https://doi.org/10.1107/S2059798322010762) |
| [8A2V](https://www.rcsb.org/structure/8A2V) | [10.2210/pdb8a2v/pdb](https://doi.org/10.2210/pdb8a2v/pdb) | [10.1107/S2052252522009150](https://doi.org/10.1107/S2052252522009150) |
| [8ARA](https://www.rcsb.org/structure/8ARA) | [10.2210/pdb8ara/pdb](https://doi.org/10.2210/pdb8ara/pdb) | [10.1107/S2059798323003248](https://doi.org/10.1107/S2059798323003248) |
| [8ARC](https://www.rcsb.org/structure/8ARC) | [10.2210/pdb8arc/pdb](https://doi.org/10.2210/pdb8arc/pdb) | [10.1107/S2059798323003248](https://doi.org/10.1107/S2059798323003248) |
| [8AS9](https://www.rcsb.org/structure/8AS9) | [10.2210/pdb8as9/pdb](https://doi.org/10.2210/pdb8as9/pdb) | [10.1098/rsob.230058](https://doi.org/10.1098/rsob.230058) |
| [8B1N](https://www.rcsb.org/structure/8B1N) | [10.2210/pdb8b1n/pdb](https://doi.org/10.2210/pdb8b1n/pdb) | [10.3389/fmolb.2023.1223830](https://doi.org/10.3389/fmolb.2023.1223830) |
| [8BFY](https://www.rcsb.org/structure/8BFY) | [10.2210/pdb8bfy/pdb](https://doi.org/10.2210/pdb8bfy/pdb) | [10.1128/spectrum.01975-23](https://doi.org/10.1128/spectrum.01975-23) |
| [8BI3](https://www.rcsb.org/structure/8BI3) | [10.2210/pdb8bi3/pdb](https://doi.org/10.2210/pdb8bi3/pdb) | [10.1002/pro.4647](https://doi.org/10.1002/pro.4647) |
| [8BJ1](https://www.rcsb.org/structure/8BJ1) | [10.2210/pdb8bj1/pdb](https://doi.org/10.2210/pdb8bj1/pdb) | [10.1016/j.plaphy.2023.02.017](https://doi.org/10.1016/j.plaphy.2023.02.017) |
| [8BJ4](https://www.rcsb.org/structure/8BJ4) | [10.2210/pdb8bj4/pdb](https://doi.org/10.2210/pdb8bj4/pdb) | [10.1016/j.plaphy.2023.02.017](https://doi.org/10.1016/j.plaphy.2023.02.017) |
| [8BKF](https://www.rcsb.org/structure/8BKF) | [10.2210/pdb8bkf/pdb](https://doi.org/10.2210/pdb8bkf/pdb) | [10.1002/pro.4647](https://doi.org/10.1002/pro.4647) |
| [8BQG](https://www.rcsb.org/structure/8BQG) | [10.2210/pdb8bqg/pdb](https://doi.org/10.2210/pdb8bqg/pdb) | [10.3390/ijms24010476](https://doi.org/10.3390/ijms24010476) |
| [8BQH](https://www.rcsb.org/structure/8BQH) | [10.2210/pdb8bqh/pdb](https://doi.org/10.2210/pdb8bqh/pdb) | [10.3390/ijms24010476](https://doi.org/10.3390/ijms24010476) |
| [8BQI](https://www.rcsb.org/structure/8BQI) | [10.2210/pdb8bqi/pdb](https://doi.org/10.2210/pdb8bqi/pdb) | [10.3390/ijms24010476](https://doi.org/10.3390/ijms24010476) |
| [8BQJ](https://www.rcsb.org/structure/8BQJ) | [10.2210/pdb8bqj/pdb](https://doi.org/10.2210/pdb8bqj/pdb) | [10.3390/ijms24010476](https://doi.org/10.3390/ijms24010476) |
| [8BQK](https://www.rcsb.org/structure/8BQK) | [10.2210/pdb8bqk/pdb](https://doi.org/10.2210/pdb8bqk/pdb) | [10.3390/ijms24010476](https://doi.org/10.3390/ijms24010476) |
| [8BXT](https://www.rcsb.org/structure/8BXT) | [10.2210/pdb8bxt/pdb](https://doi.org/10.2210/pdb8bxt/pdb) | [10.1038/s41587-023-02018-w](https://doi.org/10.1038/s41587-023-02018-w) |
| [8C23](https://www.rcsb.org/structure/8C23) | [10.2210/pdb8c23/pdb](https://doi.org/10.2210/pdb8c23/pdb) | [10.1002/pro.4647](https://doi.org/10.1002/pro.4647) |
| [8CDF](https://www.rcsb.org/structure/8CDF) | [10.2210/pdb8cdf/pdb](https://doi.org/10.2210/pdb8cdf/pdb) |  |
| [8CJD](https://www.rcsb.org/structure/8CJD) | [10.2210/pdb8cjd/pdb](https://doi.org/10.2210/pdb8cjd/pdb) | [10.1107/S2059798323004254](https://doi.org/10.1107/S2059798323004254) |
| [8CJE](https://www.rcsb.org/structure/8CJE) | [10.2210/pdb8cje/pdb](https://doi.org/10.2210/pdb8cje/pdb) | [10.1107/S2059798323004254](https://doi.org/10.1107/S2059798323004254) |
| [8CJF](https://www.rcsb.org/structure/8CJF) | [10.2210/pdb8cjf/pdb](https://doi.org/10.2210/pdb8cjf/pdb) | [10.1107/S2059798323004254](https://doi.org/10.1107/S2059798323004254) |
| [8CJG](https://www.rcsb.org/structure/8CJG) | [10.2210/pdb8cjg/pdb](https://doi.org/10.2210/pdb8cjg/pdb) | [10.1107/S2059798323004254](https://doi.org/10.1107/S2059798323004254) |
| [8CLZ](https://www.rcsb.org/structure/8CLZ) | [10.2210/pdb8clz/pdb](https://doi.org/10.2210/pdb8clz/pdb) | [10.1107/S2059798323005648](https://doi.org/10.1107/S2059798323005648) |
| [8CM6](https://www.rcsb.org/structure/8CM6) | [10.2210/pdb8cm6/pdb](https://doi.org/10.2210/pdb8cm6/pdb) | [10.1038/s41589-023-01484-2](https://doi.org/10.1038/s41589-023-01484-2) |
| [8CM7](https://www.rcsb.org/structure/8CM7) | [10.2210/pdb8cm7/pdb](https://doi.org/10.2210/pdb8cm7/pdb) | [10.1038/s41589-023-01484-2](https://doi.org/10.1038/s41589-023-01484-2) |
| [8COL](https://www.rcsb.org/structure/8COL) | [10.2210/pdb8col/pdb](https://doi.org/10.2210/pdb8col/pdb) | [10.1107/S2059798323005648](https://doi.org/10.1107/S2059798323005648) |
| [8CX4](https://www.rcsb.org/structure/8CX4) | [10.2210/pdb8cx4/pdb](https://doi.org/10.2210/pdb8cx4/pdb) | [10.1038/s41586-022-05501-7](https://doi.org/10.1038/s41586-022-05501-7) |
| [8D30](https://www.rcsb.org/structure/8D30) | [10.2210/pdb8d30/pdb](https://doi.org/10.2210/pdb8d30/pdb) |  |
| [8DA3](https://www.rcsb.org/structure/8DA3) | [10.2210/pdb8da3/pdb](https://doi.org/10.2210/pdb8da3/pdb) | [10.1126/science.adh1720](https://doi.org/10.1126/science.adh1720) |
| [8DA4](https://www.rcsb.org/structure/8DA4) | [10.2210/pdb8da4/pdb](https://doi.org/10.2210/pdb8da4/pdb) | [10.1126/science.adh1720](https://doi.org/10.1126/science.adh1720) |
| [8DA5](https://www.rcsb.org/structure/8DA5) | [10.2210/pdb8da5/pdb](https://doi.org/10.2210/pdb8da5/pdb) | [10.1126/science.adh1720](https://doi.org/10.1126/science.adh1720) |
| [8DA7](https://www.rcsb.org/structure/8DA7) | [10.2210/pdb8da7/pdb](https://doi.org/10.2210/pdb8da7/pdb) | [10.1126/science.adh1720](https://doi.org/10.1126/science.adh1720) |
| [8DOP](https://www.rcsb.org/structure/8DOP) | [10.2210/pdb8dop/pdb](https://doi.org/10.2210/pdb8dop/pdb) |  |
| [8DOQ](https://www.rcsb.org/structure/8DOQ) | [10.2210/pdb8doq/pdb](https://doi.org/10.2210/pdb8doq/pdb) |  |
| [8DOR](https://www.rcsb.org/structure/8DOR) | [10.2210/pdb8dor/pdb](https://doi.org/10.2210/pdb8dor/pdb) | [10.1107/S2053230X24006472](https://doi.org/10.1107/S2053230X24006472) |
| [8DOS](https://www.rcsb.org/structure/8DOS) | [10.2210/pdb8dos/pdb](https://doi.org/10.2210/pdb8dos/pdb) |  |
| [8DQ9](https://www.rcsb.org/structure/8DQ9) | [10.2210/pdb8dq9/pdb](https://doi.org/10.2210/pdb8dq9/pdb) |  |
| [8DQC](https://www.rcsb.org/structure/8DQC) | [10.2210/pdb8dqc/pdb](https://doi.org/10.2210/pdb8dqc/pdb) |  |
| [8DUR](https://www.rcsb.org/structure/8DUR) | [10.2210/pdb8dur/pdb](https://doi.org/10.2210/pdb8dur/pdb) |  |
| [8DYE](https://www.rcsb.org/structure/8DYE) | [10.2210/pdb8dye/pdb](https://doi.org/10.2210/pdb8dye/pdb) | [10.1038/s41467-023-44563-7](https://doi.org/10.1038/s41467-023-44563-7) |
| [8DYS](https://www.rcsb.org/structure/8DYS) | [10.2210/pdb8dys/pdb](https://doi.org/10.2210/pdb8dys/pdb) |  |
| [8DZ8](https://www.rcsb.org/structure/8DZ8) | [10.2210/pdb8dz8/pdb](https://doi.org/10.2210/pdb8dz8/pdb) | [10.1038/s41589-023-01313-6](https://doi.org/10.1038/s41589-023-01313-6) |
| [8E1C](https://www.rcsb.org/structure/8E1C) | [10.2210/pdb8e1c/pdb](https://doi.org/10.2210/pdb8e1c/pdb) | [10.1016/j.yjsbx.2026.100166](https://doi.org/10.1016/j.yjsbx.2026.100166) |
| [8E2N](https://www.rcsb.org/structure/8E2N) | [10.2210/pdb8e2n/pdb](https://doi.org/10.2210/pdb8e2n/pdb) | [10.1016/j.yjsbx.2026.100166](https://doi.org/10.1016/j.yjsbx.2026.100166) |
| [8E5V](https://www.rcsb.org/structure/8E5V) | [10.2210/pdb8e5v/pdb](https://doi.org/10.2210/pdb8e5v/pdb) | [10.7554/eLife.84006](https://doi.org/10.7554/eLife.84006) |
| [8E60](https://www.rcsb.org/structure/8E60) | [10.2210/pdb8e60/pdb](https://doi.org/10.2210/pdb8e60/pdb) | [10.7554/eLife.84006](https://doi.org/10.7554/eLife.84006) |
| [8E6I](https://www.rcsb.org/structure/8E6I) | [10.2210/pdb8e6i/pdb](https://doi.org/10.2210/pdb8e6i/pdb) | [10.7554/eLife.84006](https://doi.org/10.7554/eLife.84006) |
| [8E6L](https://www.rcsb.org/structure/8E6L) | [10.2210/pdb8e6l/pdb](https://doi.org/10.2210/pdb8e6l/pdb) | [10.7554/eLife.84006](https://doi.org/10.7554/eLife.84006) |
| [8EE2](https://www.rcsb.org/structure/8EE2) | [10.2210/pdb8ee2/pdb](https://doi.org/10.2210/pdb8ee2/pdb) | [10.1016/j.yjsbx.2026.100166](https://doi.org/10.1016/j.yjsbx.2026.100166) |
| [8EES](https://www.rcsb.org/structure/8EES) | [10.2210/pdb8ees/pdb](https://doi.org/10.2210/pdb8ees/pdb) |  |
| [8EGM](https://www.rcsb.org/structure/8EGM) | [10.2210/pdb8egm/pdb](https://doi.org/10.2210/pdb8egm/pdb) |  |
| [8EK7](https://www.rcsb.org/structure/8EK7) | [10.2210/pdb8ek7/pdb](https://doi.org/10.2210/pdb8ek7/pdb) |  |
| [8ELN](https://www.rcsb.org/structure/8ELN) | [10.2210/pdb8eln/pdb](https://doi.org/10.2210/pdb8eln/pdb) | [10.1016/j.yjsbx.2026.100166](https://doi.org/10.1016/j.yjsbx.2026.100166) |
| [8EM8](https://www.rcsb.org/structure/8EM8) | [10.2210/pdb8em8/pdb](https://doi.org/10.2210/pdb8em8/pdb) | [10.1021/acs.jmedchem.3c01795](https://doi.org/10.1021/acs.jmedchem.3c01795) |
| [8EOM](https://www.rcsb.org/structure/8EOM) | [10.2210/pdb8eom/pdb](https://doi.org/10.2210/pdb8eom/pdb) |  |
| [8EPS](https://www.rcsb.org/structure/8EPS) | [10.2210/pdb8eps/pdb](https://doi.org/10.2210/pdb8eps/pdb) |  |
| [8EVD](https://www.rcsb.org/structure/8EVD) | [10.2210/pdb8evd/pdb](https://doi.org/10.2210/pdb8evd/pdb) | [10.1016/j.yjsbx.2026.100166](https://doi.org/10.1016/j.yjsbx.2026.100166) |
| [8EW4](https://www.rcsb.org/structure/8EW4) | [10.2210/pdb8ew4/pdb](https://doi.org/10.2210/pdb8ew4/pdb) | [10.1039/D3SC01723K](https://doi.org/10.1039/D3SC01723K) |
| [8EY5](https://www.rcsb.org/structure/8EY5) | [10.2210/pdb8ey5/pdb](https://doi.org/10.2210/pdb8ey5/pdb) | [10.1039/D3SC01723K](https://doi.org/10.1039/D3SC01723K) |
| [8F6U](https://www.rcsb.org/structure/8F6U) | [10.2210/pdb8f6u/pdb](https://doi.org/10.2210/pdb8f6u/pdb) | [10.1016/j.yjsbx.2026.100166](https://doi.org/10.1016/j.yjsbx.2026.100166) |
| [8F8E](https://www.rcsb.org/structure/8F8E) | [10.2210/pdb8f8e/pdb](https://doi.org/10.2210/pdb8f8e/pdb) |  |
| [8F8O](https://www.rcsb.org/structure/8F8O) | [10.2210/pdb8f8o/pdb](https://doi.org/10.2210/pdb8f8o/pdb) | [10.1021/acsomega.3c08231](https://doi.org/10.1021/acsomega.3c08231) |
| [8F8U](https://www.rcsb.org/structure/8F8U) | [10.2210/pdb8f8u/pdb](https://doi.org/10.2210/pdb8f8u/pdb) |  |
| [8FFE](https://www.rcsb.org/structure/8FFE) | [10.2210/pdb8ffe/pdb](https://doi.org/10.2210/pdb8ffe/pdb) | [10.1073/pnas.2218238120](https://doi.org/10.1073/pnas.2218238120) |
| [8FG7](https://www.rcsb.org/structure/8FG7) | [10.2210/pdb8fg7/pdb](https://doi.org/10.2210/pdb8fg7/pdb) | [10.1101/2023.06.03.542675](https://doi.org/10.1101/2023.06.03.542675) |
| [8FHJ](https://www.rcsb.org/structure/8FHJ) | [10.2210/pdb8fhj/pdb](https://doi.org/10.2210/pdb8fhj/pdb) | [10.1107/S2053230X23003035](https://doi.org/10.1107/S2053230X23003035) |
| [8FI3](https://www.rcsb.org/structure/8FI3) | [10.2210/pdb8fi3/pdb](https://doi.org/10.2210/pdb8fi3/pdb) |  |
| [8FI4](https://www.rcsb.org/structure/8FI4) | [10.2210/pdb8fi4/pdb](https://doi.org/10.2210/pdb8fi4/pdb) |  |
| [8FI5](https://www.rcsb.org/structure/8FI5) | [10.2210/pdb8fi5/pdb](https://doi.org/10.2210/pdb8fi5/pdb) |  |
| [8FI6](https://www.rcsb.org/structure/8FI6) | [10.2210/pdb8fi6/pdb](https://doi.org/10.2210/pdb8fi6/pdb) |  |
| [8FMG](https://www.rcsb.org/structure/8FMG) | [10.2210/pdb8fmg/pdb](https://doi.org/10.2210/pdb8fmg/pdb) | [10.1038/s41594-024-01220-x](https://doi.org/10.1038/s41594-024-01220-x) |
| [8FRE](https://www.rcsb.org/structure/8FRE) | [10.2210/pdb8fre/pdb](https://doi.org/10.2210/pdb8fre/pdb) | [10.1038/s41589-024-01632-2](https://doi.org/10.1038/s41589-024-01632-2) |
| [8FT7](https://www.rcsb.org/structure/8FT7) | [10.2210/pdb8ft7/pdb](https://doi.org/10.2210/pdb8ft7/pdb) |  |
| [8FT8](https://www.rcsb.org/structure/8FT8) | [10.2210/pdb8ft8/pdb](https://doi.org/10.2210/pdb8ft8/pdb) | [10.1107/S2059798323007246](https://doi.org/10.1107/S2059798323007246) |
| [8FUY](https://www.rcsb.org/structure/8FUY) | [10.2210/pdb8fuy/pdb](https://doi.org/10.2210/pdb8fuy/pdb) |  |
| [8G0R](https://www.rcsb.org/structure/8G0R) | [10.2210/pdb8g0r/pdb](https://doi.org/10.2210/pdb8g0r/pdb) |  |
| [8G0S](https://www.rcsb.org/structure/8G0S) | [10.2210/pdb8g0s/pdb](https://doi.org/10.2210/pdb8g0s/pdb) |  |
| [8G0T](https://www.rcsb.org/structure/8G0T) | [10.2210/pdb8g0t/pdb](https://doi.org/10.2210/pdb8g0t/pdb) | [10.1038/s41467-025-64183-7](https://doi.org/10.1038/s41467-025-64183-7) |
| [8G0U](https://www.rcsb.org/structure/8G0U) | [10.2210/pdb8g0u/pdb](https://doi.org/10.2210/pdb8g0u/pdb) |  |
| [8G0V](https://www.rcsb.org/structure/8G0V) | [10.2210/pdb8g0v/pdb](https://doi.org/10.2210/pdb8g0v/pdb) |  |
| [8G28](https://www.rcsb.org/structure/8G28) | [10.2210/pdb8g28/pdb](https://doi.org/10.2210/pdb8g28/pdb) |  |
| [8G2G](https://www.rcsb.org/structure/8G2G) | [10.2210/pdb8g2g/pdb](https://doi.org/10.2210/pdb8g2g/pdb) | [10.1016/j.apsb.2023.07.022](https://doi.org/10.1016/j.apsb.2023.07.022) |
| [8G82](https://www.rcsb.org/structure/8G82) | [10.2210/pdb8g82/pdb](https://doi.org/10.2210/pdb8g82/pdb) | [10.1107/S2052252524000289](https://doi.org/10.1107/S2052252524000289) |
| [8GCA](https://www.rcsb.org/structure/8GCA) | [10.2210/pdb8gca/pdb](https://doi.org/10.2210/pdb8gca/pdb) | [10.1101/2023.06.03.542675](https://doi.org/10.1101/2023.06.03.542675) |
| [8GI4](https://www.rcsb.org/structure/8GI4) | [10.2210/pdb8gi4/pdb](https://doi.org/10.2210/pdb8gi4/pdb) | [10.1038/s41467-023-44148-4](https://doi.org/10.1038/s41467-023-44148-4) |
| [8GJR](https://www.rcsb.org/structure/8GJR) | [10.2210/pdb8gjr/pdb](https://doi.org/10.2210/pdb8gjr/pdb) | [10.1016/j.yjsbx.2026.100166](https://doi.org/10.1016/j.yjsbx.2026.100166) |
| [8GM6](https://www.rcsb.org/structure/8GM6) | [10.2210/pdb8gm6/pdb](https://doi.org/10.2210/pdb8gm6/pdb) | [10.1016/j.jbc.2023.105503](https://doi.org/10.1016/j.jbc.2023.105503) |
| [8GUV](https://www.rcsb.org/structure/8GUV) | [10.2210/pdb8guv/pdb](https://doi.org/10.2210/pdb8guv/pdb) |  |
| [8GZ5](https://www.rcsb.org/structure/8GZ5) | [10.2210/pdb8gz5/pdb](https://doi.org/10.2210/pdb8gz5/pdb) | [10.1093/jb/mvac096](https://doi.org/10.1093/jb/mvac096) |
| [8GZ6](https://www.rcsb.org/structure/8GZ6) | [10.2210/pdb8gz6/pdb](https://doi.org/10.2210/pdb8gz6/pdb) | [10.1093/jb/mvac096](https://doi.org/10.1093/jb/mvac096) |
| [8HKR](https://www.rcsb.org/structure/8HKR) | [10.2210/pdb8hkr/pdb](https://doi.org/10.2210/pdb8hkr/pdb) | [10.1038/s41467-023-43940-6](https://doi.org/10.1038/s41467-023-43940-6) |
| [8HL7](https://www.rcsb.org/structure/8HL7) | [10.2210/pdb8hl7/pdb](https://doi.org/10.2210/pdb8hl7/pdb) | [10.1016/j.isci.2023.107222](https://doi.org/10.1016/j.isci.2023.107222) |
| [8HRZ](https://www.rcsb.org/structure/8HRZ) | [10.2210/pdb8hrz/pdb](https://doi.org/10.2210/pdb8hrz/pdb) | [10.5012/jkcs.2024.68.1.25](https://doi.org/10.5012/jkcs.2024.68.1.25) |
| [8IBT](https://www.rcsb.org/structure/8IBT) | [10.2210/pdb8ibt/pdb](https://doi.org/10.2210/pdb8ibt/pdb) | [10.20517/mrr.2023.14](https://doi.org/10.20517/mrr.2023.14) |
| [8IC7](https://www.rcsb.org/structure/8IC7) | [10.2210/pdb8ic7/pdb](https://doi.org/10.2210/pdb8ic7/pdb) | [10.1038/s41467-023-41431-2](https://doi.org/10.1038/s41467-023-41431-2) |
| [8JC1](https://www.rcsb.org/structure/8JC1) | [10.2210/pdb8jc1/pdb](https://doi.org/10.2210/pdb8jc1/pdb) | [10.1002/2211-5463.13874](https://doi.org/10.1002/2211-5463.13874) |
| [8JQQ](https://www.rcsb.org/structure/8JQQ) | [10.2210/pdb8jqq/pdb](https://doi.org/10.2210/pdb8jqq/pdb) | [10.1016/j.jbc.2023.105508](https://doi.org/10.1016/j.jbc.2023.105508) |
| [8JWD](https://www.rcsb.org/structure/8JWD) | [10.2210/pdb8jwd/pdb](https://doi.org/10.2210/pdb8jwd/pdb) | [10.1107/S2053230X23009123](https://doi.org/10.1107/S2053230X23009123) |
| [8JYH](https://www.rcsb.org/structure/8JYH) | [10.2210/pdb8jyh/pdb](https://doi.org/10.2210/pdb8jyh/pdb) | [10.1021/acs.jnatprod.3c00662](https://doi.org/10.1021/acs.jnatprod.3c00662) |
| [8JYI](https://www.rcsb.org/structure/8JYI) | [10.2210/pdb8jyi/pdb](https://doi.org/10.2210/pdb8jyi/pdb) | [10.1021/acs.jnatprod.3c00662](https://doi.org/10.1021/acs.jnatprod.3c00662) |
| [8JYJ](https://www.rcsb.org/structure/8JYJ) | [10.2210/pdb8jyj/pdb](https://doi.org/10.2210/pdb8jyj/pdb) | [10.1021/acs.jnatprod.3c00662](https://doi.org/10.1021/acs.jnatprod.3c00662) |
| [8K4Q](https://www.rcsb.org/structure/8K4Q) | [10.2210/pdb8k4q/pdb](https://doi.org/10.2210/pdb8k4q/pdb) | [10.1016/j.jaci.2024.05.027](https://doi.org/10.1016/j.jaci.2024.05.027) |
| [8K7Y](https://www.rcsb.org/structure/8K7Y) | [10.2210/pdb8k7y/pdb](https://doi.org/10.2210/pdb8k7y/pdb) | [10.1007/s00253-024-13014-8](https://doi.org/10.1007/s00253-024-13014-8) |
| [8K9N](https://www.rcsb.org/structure/8K9N) | [10.2210/pdb8k9n/pdb](https://doi.org/10.2210/pdb8k9n/pdb) | [10.1021/acs.biochem.3c00517](https://doi.org/10.1021/acs.biochem.3c00517) |
| [8KCE](https://www.rcsb.org/structure/8KCE) | [10.2210/pdb8kce/pdb](https://doi.org/10.2210/pdb8kce/pdb) | [10.1111/febs.17296](https://doi.org/10.1111/febs.17296) |
| [8KG2](https://www.rcsb.org/structure/8KG2) | [10.2210/pdb8kg2/pdb](https://doi.org/10.2210/pdb8kg2/pdb) | [10.5012/jkcs.2023.67.5.348](https://doi.org/10.5012/jkcs.2023.67.5.348) |
| [8OQH](https://www.rcsb.org/structure/8OQH) | [10.2210/pdb8oqh/pdb](https://doi.org/10.2210/pdb8oqh/pdb) | [10.1016/j.str.2025.11.003](https://doi.org/10.1016/j.str.2025.11.003) |
| [8ORI](https://www.rcsb.org/structure/8ORI) | [10.2210/pdb8ori/pdb](https://doi.org/10.2210/pdb8ori/pdb) | [10.1107/S2059798323005648](https://doi.org/10.1107/S2059798323005648) |
| [8OSP](https://www.rcsb.org/structure/8OSP) | [10.2210/pdb8osp/pdb](https://doi.org/10.2210/pdb8osp/pdb) | [10.1107/S2053230X2300571X](https://doi.org/10.1107/S2053230X2300571X) |
| [8OSW](https://www.rcsb.org/structure/8OSW) | [10.2210/pdb8osw/pdb](https://doi.org/10.2210/pdb8osw/pdb) | [10.1107/S2059798323005648](https://doi.org/10.1107/S2059798323005648) |
| [8OTL](https://www.rcsb.org/structure/8OTL) | [10.2210/pdb8otl/pdb](https://doi.org/10.2210/pdb8otl/pdb) | [10.1016/j.bioorg.2023.107032](https://doi.org/10.1016/j.bioorg.2023.107032) |
| [8OTM](https://www.rcsb.org/structure/8OTM) | [10.2210/pdb8otm/pdb](https://doi.org/10.2210/pdb8otm/pdb) | [10.1016/j.ejmech.2023.115646](https://doi.org/10.1016/j.ejmech.2023.115646) |
| [8OWC](https://www.rcsb.org/structure/8OWC) | [10.2210/pdb8owc/pdb](https://doi.org/10.2210/pdb8owc/pdb) | [10.1002/chem.202400900](https://doi.org/10.1002/chem.202400900) |
| [8P2Q](https://www.rcsb.org/structure/8P2Q) | [10.2210/pdb8p2q/pdb](https://doi.org/10.2210/pdb8p2q/pdb) | [10.1002/chem.202400900](https://doi.org/10.1002/chem.202400900) |
| [8PIE](https://www.rcsb.org/structure/8PIE) | [10.2210/pdb8pie/pdb](https://doi.org/10.2210/pdb8pie/pdb) | [10.1371/journal.pbio.3002743](https://doi.org/10.1371/journal.pbio.3002743) |
| [8PIW](https://www.rcsb.org/structure/8PIW) | [10.2210/pdb8piw/pdb](https://doi.org/10.2210/pdb8piw/pdb) | [10.1002/chem.202400900](https://doi.org/10.1002/chem.202400900) |
| [8POB](https://www.rcsb.org/structure/8POB) | [10.2210/pdb8pob/pdb](https://doi.org/10.2210/pdb8pob/pdb) | [10.1002/chem.202400900](https://doi.org/10.1002/chem.202400900) |
| [8PQ9](https://www.rcsb.org/structure/8PQ9) | [10.2210/pdb8pq9/pdb](https://doi.org/10.2210/pdb8pq9/pdb) | [10.1038/s41467-023-44376-8](https://doi.org/10.1038/s41467-023-44376-8) |
| [8PQA](https://www.rcsb.org/structure/8PQA) | [10.2210/pdb8pqa/pdb](https://doi.org/10.2210/pdb8pqa/pdb) | [10.1038/s41467-023-44376-8](https://doi.org/10.1038/s41467-023-44376-8) |
| [8PQC](https://www.rcsb.org/structure/8PQC) | [10.2210/pdb8pqc/pdb](https://doi.org/10.2210/pdb8pqc/pdb) | [10.1038/s41467-023-44376-8](https://doi.org/10.1038/s41467-023-44376-8) |
| [8PQE](https://www.rcsb.org/structure/8PQE) | [10.2210/pdb8pqe/pdb](https://doi.org/10.2210/pdb8pqe/pdb) | [10.1038/s41467-023-44376-8](https://doi.org/10.1038/s41467-023-44376-8) |
| [8PQF](https://www.rcsb.org/structure/8PQF) | [10.2210/pdb8pqf/pdb](https://doi.org/10.2210/pdb8pqf/pdb) | [10.1038/s41467-023-44376-8](https://doi.org/10.1038/s41467-023-44376-8) |
| [8PQG](https://www.rcsb.org/structure/8PQG) | [10.2210/pdb8pqg/pdb](https://doi.org/10.2210/pdb8pqg/pdb) | [10.1038/s41467-023-44376-8](https://doi.org/10.1038/s41467-023-44376-8) |
| [8PQH](https://www.rcsb.org/structure/8PQH) | [10.2210/pdb8pqh/pdb](https://doi.org/10.2210/pdb8pqh/pdb) | [10.1038/s41467-023-44376-8](https://doi.org/10.1038/s41467-023-44376-8) |
| [8PQI](https://www.rcsb.org/structure/8PQI) | [10.2210/pdb8pqi/pdb](https://doi.org/10.2210/pdb8pqi/pdb) | [10.1038/s41467-023-44376-8](https://doi.org/10.1038/s41467-023-44376-8) |
| [8PQJ](https://www.rcsb.org/structure/8PQJ) | [10.2210/pdb8pqj/pdb](https://doi.org/10.2210/pdb8pqj/pdb) | [10.1038/s41467-023-44376-8](https://doi.org/10.1038/s41467-023-44376-8) |
| [8PQK](https://www.rcsb.org/structure/8PQK) | [10.2210/pdb8pqk/pdb](https://doi.org/10.2210/pdb8pqk/pdb) | [10.1038/s41467-023-44376-8](https://doi.org/10.1038/s41467-023-44376-8) |
| [8Q2F](https://www.rcsb.org/structure/8Q2F) | [10.2210/pdb8q2f/pdb](https://doi.org/10.2210/pdb8q2f/pdb) | [10.26434/chemrxiv-2024-j0229-v2](https://doi.org/10.26434/chemrxiv-2024-j0229-v2) |
| [8Q90](https://www.rcsb.org/structure/8Q90) | [10.2210/pdb8q90/pdb](https://doi.org/10.2210/pdb8q90/pdb) | [10.1016/j.ijbiomac.2024.129541](https://doi.org/10.1016/j.ijbiomac.2024.129541) |
| [8QCU](https://www.rcsb.org/structure/8QCU) | [10.2210/pdb8qcu/pdb](https://doi.org/10.2210/pdb8qcu/pdb) | [10.1107/S2052252524002598](https://doi.org/10.1107/S2052252524002598) |
| [8QK1](https://www.rcsb.org/structure/8QK1) | [10.2210/pdb8qk1/pdb](https://doi.org/10.2210/pdb8qk1/pdb) | [10.1021/acs.biochem.4c00187](https://doi.org/10.1021/acs.biochem.4c00187) |
| [8QXW](https://www.rcsb.org/structure/8QXW) | [10.2210/pdb8qxw/pdb](https://doi.org/10.2210/pdb8qxw/pdb) | [10.1002/1873-3468.14797](https://doi.org/10.1002/1873-3468.14797) |
| [8QXX](https://www.rcsb.org/structure/8QXX) | [10.2210/pdb8qxx/pdb](https://doi.org/10.2210/pdb8qxx/pdb) | [10.1002/1873-3468.14797](https://doi.org/10.1002/1873-3468.14797) |
| [8R0D](https://www.rcsb.org/structure/8R0D) | [10.2210/pdb8r0d/pdb](https://doi.org/10.2210/pdb8r0d/pdb) | [10.1038/s41467-026-76435-1](https://doi.org/10.1038/s41467-026-76435-1) |
| [8R2G](https://www.rcsb.org/structure/8R2G) | [10.2210/pdb8r2g/pdb](https://doi.org/10.2210/pdb8r2g/pdb) | [10.1038/s41467-024-52699-3](https://doi.org/10.1038/s41467-024-52699-3) |
| [8R5Q](https://www.rcsb.org/structure/8R5Q) | [10.2210/pdb8r5q/pdb](https://doi.org/10.2210/pdb8r5q/pdb) | [10.1038/s41598-024-78981-4](https://doi.org/10.1038/s41598-024-78981-4) |
| [8R8A](https://www.rcsb.org/structure/8R8A) | [10.2210/pdb8r8a/pdb](https://doi.org/10.2210/pdb8r8a/pdb) | [10.3762/bjoc.20.31](https://doi.org/10.3762/bjoc.20.31) |
| [8R8C](https://www.rcsb.org/structure/8R8C) | [10.2210/pdb8r8c/pdb](https://doi.org/10.2210/pdb8r8c/pdb) | [10.3762/bjoc.20.31](https://doi.org/10.3762/bjoc.20.31) |
| [8RCA](https://www.rcsb.org/structure/8RCA) | [10.2210/pdb8rca/pdb](https://doi.org/10.2210/pdb8rca/pdb) | [10.1039/d4sc02394c](https://doi.org/10.1039/d4sc02394c) |
| [8RCC](https://www.rcsb.org/structure/8RCC) | [10.2210/pdb8rcc/pdb](https://doi.org/10.2210/pdb8rcc/pdb) | [10.1039/d4sc02394c](https://doi.org/10.1039/d4sc02394c) |
| [8RCG](https://www.rcsb.org/structure/8RCG) | [10.2210/pdb8rcg/pdb](https://doi.org/10.2210/pdb8rcg/pdb) | [10.1107/S2053230X24003911](https://doi.org/10.1107/S2053230X24003911) |
| [8RNZ](https://www.rcsb.org/structure/8RNZ) | [10.2210/pdb8rnz/pdb](https://doi.org/10.2210/pdb8rnz/pdb) | [10.1038/s41598-025-19915-6](https://doi.org/10.1038/s41598-025-19915-6) |
| [8RPX](https://www.rcsb.org/structure/8RPX) | [10.2210/pdb8rpx/pdb](https://doi.org/10.2210/pdb8rpx/pdb) | [10.1093/nar/gkae634](https://doi.org/10.1093/nar/gkae634) |
| [8RQH](https://www.rcsb.org/structure/8RQH) | [10.2210/pdb8rqh/pdb](https://doi.org/10.2210/pdb8rqh/pdb) | [10.1039/d4sc01715c](https://doi.org/10.1039/d4sc01715c) |
| [8S1R](https://www.rcsb.org/structure/8S1R) | [10.2210/pdb8s1r/pdb](https://doi.org/10.2210/pdb8s1r/pdb) | [10.1042/BCJ20240126](https://doi.org/10.1042/BCJ20240126) |
| [8S3A](https://www.rcsb.org/structure/8S3A) | [10.2210/pdb8s3a/pdb](https://doi.org/10.2210/pdb8s3a/pdb) | [10.1016/j.ijbiomac.2024.134648](https://doi.org/10.1016/j.ijbiomac.2024.134648) |
| [8S3B](https://www.rcsb.org/structure/8S3B) | [10.2210/pdb8s3b/pdb](https://doi.org/10.2210/pdb8s3b/pdb) | [10.1016/j.ijbiomac.2024.134648](https://doi.org/10.1016/j.ijbiomac.2024.134648) |
| [8S3C](https://www.rcsb.org/structure/8S3C) | [10.2210/pdb8s3c/pdb](https://doi.org/10.2210/pdb8s3c/pdb) | [10.1016/j.ijbiomac.2024.134648](https://doi.org/10.1016/j.ijbiomac.2024.134648) |
| [8S3D](https://www.rcsb.org/structure/8S3D) | [10.2210/pdb8s3d/pdb](https://doi.org/10.2210/pdb8s3d/pdb) | [10.1016/j.ijbiomac.2024.134648](https://doi.org/10.1016/j.ijbiomac.2024.134648) |
| [8S84](https://www.rcsb.org/structure/8S84) | [10.2210/pdb8s84/pdb](https://doi.org/10.2210/pdb8s84/pdb) | [10.1093/nar/gkae1156](https://doi.org/10.1093/nar/gkae1156) |
| [8S87](https://www.rcsb.org/structure/8S87) | [10.2210/pdb8s87/pdb](https://doi.org/10.2210/pdb8s87/pdb) | [10.1093/nar/gkae1156](https://doi.org/10.1093/nar/gkae1156) |
| [8S8A](https://www.rcsb.org/structure/8S8A) | [10.2210/pdb8s8a/pdb](https://doi.org/10.2210/pdb8s8a/pdb) | [10.7554/eLife.93094](https://doi.org/10.7554/eLife.93094) |
| [8SA7](https://www.rcsb.org/structure/8SA7) | [10.2210/pdb8sa7/pdb](https://doi.org/10.2210/pdb8sa7/pdb) |  |
| [8SA9](https://www.rcsb.org/structure/8SA9) | [10.2210/pdb8sa9/pdb](https://doi.org/10.2210/pdb8sa9/pdb) |  |
| [8SAA](https://www.rcsb.org/structure/8SAA) | [10.2210/pdb8saa/pdb](https://doi.org/10.2210/pdb8saa/pdb) |  |
| [8SAB](https://www.rcsb.org/structure/8SAB) | [10.2210/pdb8sab/pdb](https://doi.org/10.2210/pdb8sab/pdb) |  |
| [8SAC](https://www.rcsb.org/structure/8SAC) | [10.2210/pdb8sac/pdb](https://doi.org/10.2210/pdb8sac/pdb) |  |
| [8SAD](https://www.rcsb.org/structure/8SAD) | [10.2210/pdb8sad/pdb](https://doi.org/10.2210/pdb8sad/pdb) |  |
| [8SAE](https://www.rcsb.org/structure/8SAE) | [10.2210/pdb8sae/pdb](https://doi.org/10.2210/pdb8sae/pdb) |  |
| [8SBN](https://www.rcsb.org/structure/8SBN) | [10.2210/pdb8sbn/pdb](https://doi.org/10.2210/pdb8sbn/pdb) |  |
| [8SBO](https://www.rcsb.org/structure/8SBO) | [10.2210/pdb8sbo/pdb](https://doi.org/10.2210/pdb8sbo/pdb) |  |
| [8SBV](https://www.rcsb.org/structure/8SBV) | [10.2210/pdb8sbv/pdb](https://doi.org/10.2210/pdb8sbv/pdb) |  |
| [8SBW](https://www.rcsb.org/structure/8SBW) | [10.2210/pdb8sbw/pdb](https://doi.org/10.2210/pdb8sbw/pdb) |  |
| [8SBX](https://www.rcsb.org/structure/8SBX) | [10.2210/pdb8sbx/pdb](https://doi.org/10.2210/pdb8sbx/pdb) |  |
| [8SBY](https://www.rcsb.org/structure/8SBY) | [10.2210/pdb8sby/pdb](https://doi.org/10.2210/pdb8sby/pdb) |  |
| [8SBZ](https://www.rcsb.org/structure/8SBZ) | [10.2210/pdb8sbz/pdb](https://doi.org/10.2210/pdb8sbz/pdb) |  |
| [8SC0](https://www.rcsb.org/structure/8SC0) | [10.2210/pdb8sc0/pdb](https://doi.org/10.2210/pdb8sc0/pdb) |  |
| [8SDW](https://www.rcsb.org/structure/8SDW) | [10.2210/pdb8sdw/pdb](https://doi.org/10.2210/pdb8sdw/pdb) | [10.1371/journal.pone.0295103](https://doi.org/10.1371/journal.pone.0295103) |
| [8SF3](https://www.rcsb.org/structure/8SF3) | [10.2210/pdb8sf3/pdb](https://doi.org/10.2210/pdb8sf3/pdb) | [10.1016/j.jbc.2024.107879](https://doi.org/10.1016/j.jbc.2024.107879) |
| [8SHB](https://www.rcsb.org/structure/8SHB) | [10.2210/pdb8shb/pdb](https://doi.org/10.2210/pdb8shb/pdb) |  |
| [8SHJ](https://www.rcsb.org/structure/8SHJ) | [10.2210/pdb8shj/pdb](https://doi.org/10.2210/pdb8shj/pdb) | [10.1021/acs.jmedchem.3c01471](https://doi.org/10.1021/acs.jmedchem.3c01471) |
| [8SHR](https://www.rcsb.org/structure/8SHR) | [10.2210/pdb8shr/pdb](https://doi.org/10.2210/pdb8shr/pdb) |  |
| [8SIG](https://www.rcsb.org/structure/8SIG) | [10.2210/pdb8sig/pdb](https://doi.org/10.2210/pdb8sig/pdb) |  |
| [8SIH](https://www.rcsb.org/structure/8SIH) | [10.2210/pdb8sih/pdb](https://doi.org/10.2210/pdb8sih/pdb) |  |
| [8SII](https://www.rcsb.org/structure/8SII) | [10.2210/pdb8sii/pdb](https://doi.org/10.2210/pdb8sii/pdb) |  |
| [8SIO](https://www.rcsb.org/structure/8SIO) | [10.2210/pdb8sio/pdb](https://doi.org/10.2210/pdb8sio/pdb) |  |
| [8SKF](https://www.rcsb.org/structure/8SKF) | [10.2210/pdb8skf/pdb](https://doi.org/10.2210/pdb8skf/pdb) |  |
| [8SLD](https://www.rcsb.org/structure/8SLD) | [10.2210/pdb8sld/pdb](https://doi.org/10.2210/pdb8sld/pdb) | [10.1371/journal.pone.0326500](https://doi.org/10.1371/journal.pone.0326500) |
| [8SLF](https://www.rcsb.org/structure/8SLF) | [10.2210/pdb8slf/pdb](https://doi.org/10.2210/pdb8slf/pdb) | [10.1371/journal.pone.0326500](https://doi.org/10.1371/journal.pone.0326500) |
| [8SLG](https://www.rcsb.org/structure/8SLG) | [10.2210/pdb8slg/pdb](https://doi.org/10.2210/pdb8slg/pdb) | [10.1371/journal.pone.0326500](https://doi.org/10.1371/journal.pone.0326500) |
| [8SLH](https://www.rcsb.org/structure/8SLH) | [10.2210/pdb8slh/pdb](https://doi.org/10.2210/pdb8slh/pdb) |  |
| [8SLS](https://www.rcsb.org/structure/8SLS) | [10.2210/pdb8sls/pdb](https://doi.org/10.2210/pdb8sls/pdb) | [10.1038/s42003-023-05609-0](https://doi.org/10.1038/s42003-023-05609-0) |
| [8SLT](https://www.rcsb.org/structure/8SLT) | [10.2210/pdb8slt/pdb](https://doi.org/10.2210/pdb8slt/pdb) | [10.1038/s42003-023-05609-0](https://doi.org/10.1038/s42003-023-05609-0) |
| [8SLU](https://www.rcsb.org/structure/8SLU) | [10.2210/pdb8slu/pdb](https://doi.org/10.2210/pdb8slu/pdb) | [10.1038/s42003-023-05609-0](https://doi.org/10.1038/s42003-023-05609-0) |
| [8SMQ](https://www.rcsb.org/structure/8SMQ) | [10.2210/pdb8smq/pdb](https://doi.org/10.2210/pdb8smq/pdb) | [10.1002/prot.26545](https://doi.org/10.1002/prot.26545) |
| [8SNG](https://www.rcsb.org/structure/8SNG) | [10.2210/pdb8sng/pdb](https://doi.org/10.2210/pdb8sng/pdb) |  |
| [8SO5](https://www.rcsb.org/structure/8SO5) | [10.2210/pdb8so5/pdb](https://doi.org/10.2210/pdb8so5/pdb) | [10.1002/pro.4954](https://doi.org/10.1002/pro.4954) |
| [8SQP](https://www.rcsb.org/structure/8SQP) | [10.2210/pdb8sqp/pdb](https://doi.org/10.2210/pdb8sqp/pdb) | [10.1002/prot.70109](https://doi.org/10.1002/prot.70109) |
| [8SQR](https://www.rcsb.org/structure/8SQR) | [10.2210/pdb8sqr/pdb](https://doi.org/10.2210/pdb8sqr/pdb) | [10.1002/prot.70109](https://doi.org/10.1002/prot.70109) |
| [8SU6](https://www.rcsb.org/structure/8SU6) | [10.2210/pdb8su6/pdb](https://doi.org/10.2210/pdb8su6/pdb) |  |
| [8SWD](https://www.rcsb.org/structure/8SWD) | [10.2210/pdb8swd/pdb](https://doi.org/10.2210/pdb8swd/pdb) |  |
| [8SXS](https://www.rcsb.org/structure/8SXS) | [10.2210/pdb8sxs/pdb](https://doi.org/10.2210/pdb8sxs/pdb) | [10.1126/science.adl5764](https://doi.org/10.1126/science.adl5764) |
| [8T1A](https://www.rcsb.org/structure/8T1A) | [10.2210/pdb8t1a/pdb](https://doi.org/10.2210/pdb8t1a/pdb) |  |
| [8T55](https://www.rcsb.org/structure/8T55) | [10.2210/pdb8t55/pdb](https://doi.org/10.2210/pdb8t55/pdb) | [10.1021/acs.jmedchem.3c01471](https://doi.org/10.1021/acs.jmedchem.3c01471) |
| [8T5N](https://www.rcsb.org/structure/8T5N) | [10.2210/pdb8t5n/pdb](https://doi.org/10.2210/pdb8t5n/pdb) | [10.1371/journal.pone.0326500](https://doi.org/10.1371/journal.pone.0326500) |
| [8T5T](https://www.rcsb.org/structure/8T5T) | [10.2210/pdb8t5t/pdb](https://doi.org/10.2210/pdb8t5t/pdb) |  |
| [8T68](https://www.rcsb.org/structure/8T68) | [10.2210/pdb8t68/pdb](https://doi.org/10.2210/pdb8t68/pdb) |  |
| [8T7W](https://www.rcsb.org/structure/8T7W) | [10.2210/pdb8t7w/pdb](https://doi.org/10.2210/pdb8t7w/pdb) |  |
| [8T7Z](https://www.rcsb.org/structure/8T7Z) | [10.2210/pdb8t7z/pdb](https://doi.org/10.2210/pdb8t7z/pdb) |  |
| [8T85](https://www.rcsb.org/structure/8T85) | [10.2210/pdb8t85/pdb](https://doi.org/10.2210/pdb8t85/pdb) | [10.1016/j.jbc.2023.105440](https://doi.org/10.1016/j.jbc.2023.105440) |
| [8TBQ](https://www.rcsb.org/structure/8TBQ) | [10.2210/pdb8tbq/pdb](https://doi.org/10.2210/pdb8tbq/pdb) | [10.1038/s41467-024-47256-x](https://doi.org/10.1038/s41467-024-47256-x) |
| [8TBX](https://www.rcsb.org/structure/8TBX) | [10.2210/pdb8tbx/pdb](https://doi.org/10.2210/pdb8tbx/pdb) |  |
| [8TCA](https://www.rcsb.org/structure/8TCA) | [10.2210/pdb8tca/pdb](https://doi.org/10.2210/pdb8tca/pdb) | [10.1093/nar/gkaf166](https://doi.org/10.1093/nar/gkaf166) |
| [8TCH](https://www.rcsb.org/structure/8TCH) | [10.2210/pdb8tch/pdb](https://doi.org/10.2210/pdb8tch/pdb) |  |
| [8TYX](https://www.rcsb.org/structure/8TYX) | [10.2210/pdb8tyx/pdb](https://doi.org/10.2210/pdb8tyx/pdb) | [10.1038/s41586-024-07730-4](https://doi.org/10.1038/s41586-024-07730-4) |
| [8TYZ](https://www.rcsb.org/structure/8TYZ) | [10.2210/pdb8tyz/pdb](https://doi.org/10.2210/pdb8tyz/pdb) | [10.1038/s41586-024-07730-4](https://doi.org/10.1038/s41586-024-07730-4) |
| [8TZ0](https://www.rcsb.org/structure/8TZ0) | [10.2210/pdb8tz0/pdb](https://doi.org/10.2210/pdb8tz0/pdb) | [10.1038/s41586-024-07730-4](https://doi.org/10.1038/s41586-024-07730-4) |
| [8U09](https://www.rcsb.org/structure/8U09) | [10.2210/pdb8u09/pdb](https://doi.org/10.2210/pdb8u09/pdb) | [10.1038/s41467-025-57129-6](https://doi.org/10.1038/s41467-025-57129-6) |
| [8U1E](https://www.rcsb.org/structure/8U1E) | [10.2210/pdb8u1e/pdb](https://doi.org/10.2210/pdb8u1e/pdb) | [10.1107/S2053230X23010749](https://doi.org/10.1107/S2053230X23010749) |
| [8U2O](https://www.rcsb.org/structure/8U2O) | [10.2210/pdb8u2o/pdb](https://doi.org/10.2210/pdb8u2o/pdb) |  |
| [8U2P](https://www.rcsb.org/structure/8U2P) | [10.2210/pdb8u2p/pdb](https://doi.org/10.2210/pdb8u2p/pdb) | [10.1371/journal.pone.0326500](https://doi.org/10.1371/journal.pone.0326500) |
| [8U2Q](https://www.rcsb.org/structure/8U2Q) | [10.2210/pdb8u2q/pdb](https://doi.org/10.2210/pdb8u2q/pdb) |  |
| [8U2R](https://www.rcsb.org/structure/8U2R) | [10.2210/pdb8u2r/pdb](https://doi.org/10.2210/pdb8u2r/pdb) | [10.1016/j.jbc.2024.107879](https://doi.org/10.1016/j.jbc.2024.107879) |
| [8U2S](https://www.rcsb.org/structure/8U2S) | [10.2210/pdb8u2s/pdb](https://doi.org/10.2210/pdb8u2s/pdb) | [10.1016/j.jbc.2024.107879](https://doi.org/10.1016/j.jbc.2024.107879) |
| [8U2T](https://www.rcsb.org/structure/8U2T) | [10.2210/pdb8u2t/pdb](https://doi.org/10.2210/pdb8u2t/pdb) | [10.1016/j.jbc.2024.107879](https://doi.org/10.1016/j.jbc.2024.107879) |
| [8U2U](https://www.rcsb.org/structure/8U2U) | [10.2210/pdb8u2u/pdb](https://doi.org/10.2210/pdb8u2u/pdb) | [10.1016/j.jbc.2024.107879](https://doi.org/10.1016/j.jbc.2024.107879) |
| [8U2V](https://www.rcsb.org/structure/8U2V) | [10.2210/pdb8u2v/pdb](https://doi.org/10.2210/pdb8u2v/pdb) |  |
| [8U2W](https://www.rcsb.org/structure/8U2W) | [10.2210/pdb8u2w/pdb](https://doi.org/10.2210/pdb8u2w/pdb) |  |
| [8U2X](https://www.rcsb.org/structure/8U2X) | [10.2210/pdb8u2x/pdb](https://doi.org/10.2210/pdb8u2x/pdb) |  |
| [8U8W](https://www.rcsb.org/structure/8U8W) | [10.2210/pdb8u8w/pdb](https://doi.org/10.2210/pdb8u8w/pdb) |  |
| [8U90](https://www.rcsb.org/structure/8U90) | [10.2210/pdb8u90/pdb](https://doi.org/10.2210/pdb8u90/pdb) |  |
| [8U91](https://www.rcsb.org/structure/8U91) | [10.2210/pdb8u91/pdb](https://doi.org/10.2210/pdb8u91/pdb) |  |
| [8U92](https://www.rcsb.org/structure/8U92) | [10.2210/pdb8u92/pdb](https://doi.org/10.2210/pdb8u92/pdb) |  |
| [8U93](https://www.rcsb.org/structure/8U93) | [10.2210/pdb8u93/pdb](https://doi.org/10.2210/pdb8u93/pdb) |  |
| [8U94](https://www.rcsb.org/structure/8U94) | [10.2210/pdb8u94/pdb](https://doi.org/10.2210/pdb8u94/pdb) |  |
| [8U96](https://www.rcsb.org/structure/8U96) | [10.2210/pdb8u96/pdb](https://doi.org/10.2210/pdb8u96/pdb) |  |
| [8U97](https://www.rcsb.org/structure/8U97) | [10.2210/pdb8u97/pdb](https://doi.org/10.2210/pdb8u97/pdb) |  |
| [8U98](https://www.rcsb.org/structure/8U98) | [10.2210/pdb8u98/pdb](https://doi.org/10.2210/pdb8u98/pdb) |  |
| [8U99](https://www.rcsb.org/structure/8U99) | [10.2210/pdb8u99/pdb](https://doi.org/10.2210/pdb8u99/pdb) |  |
| [8U9A](https://www.rcsb.org/structure/8U9A) | [10.2210/pdb8u9a/pdb](https://doi.org/10.2210/pdb8u9a/pdb) |  |
| [8U9B](https://www.rcsb.org/structure/8U9B) | [10.2210/pdb8u9b/pdb](https://doi.org/10.2210/pdb8u9b/pdb) |  |
| [8UDN](https://www.rcsb.org/structure/8UDN) | [10.2210/pdb8udn/pdb](https://doi.org/10.2210/pdb8udn/pdb) | [10.1021/jacs.5c06094](https://doi.org/10.1021/jacs.5c06094) |
| [8UFN](https://www.rcsb.org/structure/8UFN) | [10.2210/pdb8ufn/pdb](https://doi.org/10.2210/pdb8ufn/pdb) | [10.1371/journal.ppat.1012028](https://doi.org/10.1371/journal.ppat.1012028) |
| [8UFO](https://www.rcsb.org/structure/8UFO) | [10.2210/pdb8ufo/pdb](https://doi.org/10.2210/pdb8ufo/pdb) | [10.1371/journal.ppat.1012028](https://doi.org/10.1371/journal.ppat.1012028) |
| [8UKV](https://www.rcsb.org/structure/8UKV) | [10.2210/pdb8ukv/pdb](https://doi.org/10.2210/pdb8ukv/pdb) | [10.1016/j.str.2024.05.018](https://doi.org/10.1016/j.str.2024.05.018) |
| [8UKW](https://www.rcsb.org/structure/8UKW) | [10.2210/pdb8ukw/pdb](https://doi.org/10.2210/pdb8ukw/pdb) | [10.1016/j.str.2024.05.018](https://doi.org/10.1016/j.str.2024.05.018) |
| [8UM6](https://www.rcsb.org/structure/8UM6) | [10.2210/pdb8um6/pdb](https://doi.org/10.2210/pdb8um6/pdb) | [10.1016/j.jinorgbio.2024.112501](https://doi.org/10.1016/j.jinorgbio.2024.112501) |
| [8UPA](https://www.rcsb.org/structure/8UPA) | [10.2210/pdb8upa/pdb](https://doi.org/10.2210/pdb8upa/pdb) | [10.1038/s41467-024-50919-4](https://doi.org/10.1038/s41467-024-50919-4) |
| [8UR2](https://www.rcsb.org/structure/8UR2) | [10.2210/pdb8ur2/pdb](https://doi.org/10.2210/pdb8ur2/pdb) | [10.1107/S2053230X24011105](https://doi.org/10.1107/S2053230X24011105) |
| [8UR4](https://www.rcsb.org/structure/8UR4) | [10.2210/pdb8ur4/pdb](https://doi.org/10.2210/pdb8ur4/pdb) | [10.1107/S2053230X24011105](https://doi.org/10.1107/S2053230X24011105) |
| [8UUC](https://www.rcsb.org/structure/8UUC) | [10.2210/pdb8uuc/pdb](https://doi.org/10.2210/pdb8uuc/pdb) | [10.1101/2025.01.03.631205](https://doi.org/10.1101/2025.01.03.631205) |
| [8UZ4](https://www.rcsb.org/structure/8UZ4) | [10.2210/pdb8uz4/pdb](https://doi.org/10.2210/pdb8uz4/pdb) | [10.1107/S2053230X24011105](https://doi.org/10.1107/S2053230X24011105) |
| [8UZ8](https://www.rcsb.org/structure/8UZ8) | [10.2210/pdb8uz8/pdb](https://doi.org/10.2210/pdb8uz8/pdb) |  |
| [8UZI](https://www.rcsb.org/structure/8UZI) | [10.2210/pdb8uzi/pdb](https://doi.org/10.2210/pdb8uzi/pdb) |  |
| [8UZK](https://www.rcsb.org/structure/8UZK) | [10.2210/pdb8uzk/pdb](https://doi.org/10.2210/pdb8uzk/pdb) |  |
| [8UZM](https://www.rcsb.org/structure/8UZM) | [10.2210/pdb8uzm/pdb](https://doi.org/10.2210/pdb8uzm/pdb) |  |
| [8UZN](https://www.rcsb.org/structure/8UZN) | [10.2210/pdb8uzn/pdb](https://doi.org/10.2210/pdb8uzn/pdb) |  |
| [8UZO](https://www.rcsb.org/structure/8UZO) | [10.2210/pdb8uzo/pdb](https://doi.org/10.2210/pdb8uzo/pdb) |  |
| [8V1K](https://www.rcsb.org/structure/8V1K) | [10.2210/pdb8v1k/pdb](https://doi.org/10.2210/pdb8v1k/pdb) |  |
| [8V1P](https://www.rcsb.org/structure/8V1P) | [10.2210/pdb8v1p/pdb](https://doi.org/10.2210/pdb8v1p/pdb) |  |
| [8V4P](https://www.rcsb.org/structure/8V4P) | [10.2210/pdb8v4p/pdb](https://doi.org/10.2210/pdb8v4p/pdb) |  |
| [8V4R](https://www.rcsb.org/structure/8V4R) | [10.2210/pdb8v4r/pdb](https://doi.org/10.2210/pdb8v4r/pdb) | [10.1016/j.jbc.2024.107879](https://doi.org/10.1016/j.jbc.2024.107879) |
| [8V5G](https://www.rcsb.org/structure/8V5G) | [10.2210/pdb8v5g/pdb](https://doi.org/10.2210/pdb8v5g/pdb) | [10.1016/j.bmcl.2025.130389](https://doi.org/10.1016/j.bmcl.2025.130389) |
| [8V8W](https://www.rcsb.org/structure/8V8W) | [10.2210/pdb8v8w/pdb](https://doi.org/10.2210/pdb8v8w/pdb) |  |
| [8V8X](https://www.rcsb.org/structure/8V8X) | [10.2210/pdb8v8x/pdb](https://doi.org/10.2210/pdb8v8x/pdb) |  |
| [8V8Y](https://www.rcsb.org/structure/8V8Y) | [10.2210/pdb8v8y/pdb](https://doi.org/10.2210/pdb8v8y/pdb) |  |
| [8V9Q](https://www.rcsb.org/structure/8V9Q) | [10.2210/pdb8v9q/pdb](https://doi.org/10.2210/pdb8v9q/pdb) | [10.1126/sciadv.adj8829](https://doi.org/10.1126/sciadv.adj8829) |
| [8VC5](https://www.rcsb.org/structure/8VC5) | [10.2210/pdb8vc5/pdb](https://doi.org/10.2210/pdb8vc5/pdb) | [10.1073/pnas.2504757122](https://doi.org/10.1073/pnas.2504757122) |
| [8VEH](https://www.rcsb.org/structure/8VEH) | [10.2210/pdb8veh/pdb](https://doi.org/10.2210/pdb8veh/pdb) |  |
| [8VEV](https://www.rcsb.org/structure/8VEV) | [10.2210/pdb8vev/pdb](https://doi.org/10.2210/pdb8vev/pdb) | [10.1093/nar/gkaf166](https://doi.org/10.1093/nar/gkaf166) |
| [8VGC](https://www.rcsb.org/structure/8VGC) | [10.2210/pdb8vgc/pdb](https://doi.org/10.2210/pdb8vgc/pdb) | [10.1016/j.jbc.2024.105723](https://doi.org/10.1016/j.jbc.2024.105723) |
| [8VGD](https://www.rcsb.org/structure/8VGD) | [10.2210/pdb8vgd/pdb](https://doi.org/10.2210/pdb8vgd/pdb) | [10.1016/j.jbc.2024.105723](https://doi.org/10.1016/j.jbc.2024.105723) |
| [8VIY](https://www.rcsb.org/structure/8VIY) | [10.2210/pdb8viy/pdb](https://doi.org/10.2210/pdb8viy/pdb) | [10.1021/acscatal.4c00439](https://doi.org/10.1021/acscatal.4c00439) |
| [8VJ2](https://www.rcsb.org/structure/8VJ2) | [10.2210/pdb8vj2/pdb](https://doi.org/10.2210/pdb8vj2/pdb) | [10.1107/S2053230X24010550](https://doi.org/10.1107/S2053230X24010550) |
| [8VJ3](https://www.rcsb.org/structure/8VJ3) | [10.2210/pdb8vj3/pdb](https://doi.org/10.2210/pdb8vj3/pdb) |  |
| [8VKB](https://www.rcsb.org/structure/8VKB) | [10.2210/pdb8vkb/pdb](https://doi.org/10.2210/pdb8vkb/pdb) | [10.1021/acs.jmedchem.4c00168](https://doi.org/10.1021/acs.jmedchem.4c00168) |
| [8VQW](https://www.rcsb.org/structure/8VQW) | [10.2210/pdb8vqw/pdb](https://doi.org/10.2210/pdb8vqw/pdb) |  |
| [8VQZ](https://www.rcsb.org/structure/8VQZ) | [10.2210/pdb8vqz/pdb](https://doi.org/10.2210/pdb8vqz/pdb) |  |
| [8VR0](https://www.rcsb.org/structure/8VR0) | [10.2210/pdb8vr0/pdb](https://doi.org/10.2210/pdb8vr0/pdb) |  |
| [8VR1](https://www.rcsb.org/structure/8VR1) | [10.2210/pdb8vr1/pdb](https://doi.org/10.2210/pdb8vr1/pdb) |  |
| [8VTD](https://www.rcsb.org/structure/8VTD) | [10.2210/pdb8vtd/pdb](https://doi.org/10.2210/pdb8vtd/pdb) | [10.1136/jitc-2024-008972](https://doi.org/10.1136/jitc-2024-008972) |
| [8VW0](https://www.rcsb.org/structure/8VW0) | [10.2210/pdb8vw0/pdb](https://doi.org/10.2210/pdb8vw0/pdb) |  |
| [8VW1](https://www.rcsb.org/structure/8VW1) | [10.2210/pdb8vw1/pdb](https://doi.org/10.2210/pdb8vw1/pdb) |  |
| [8VW2](https://www.rcsb.org/structure/8VW2) | [10.2210/pdb8vw2/pdb](https://doi.org/10.2210/pdb8vw2/pdb) |  |
| [8VWR](https://www.rcsb.org/structure/8VWR) | [10.2210/pdb8vwr/pdb](https://doi.org/10.2210/pdb8vwr/pdb) | [10.1016/j.jbc.2024.107509](https://doi.org/10.1016/j.jbc.2024.107509) |
| [8W0B](https://www.rcsb.org/structure/8W0B) | [10.2210/pdb8w0b/pdb](https://doi.org/10.2210/pdb8w0b/pdb) |  |
| [8W0C](https://www.rcsb.org/structure/8W0C) | [10.2210/pdb8w0c/pdb](https://doi.org/10.2210/pdb8w0c/pdb) |  |
| [8W0D](https://www.rcsb.org/structure/8W0D) | [10.2210/pdb8w0d/pdb](https://doi.org/10.2210/pdb8w0d/pdb) |  |
| [8W0H](https://www.rcsb.org/structure/8W0H) | [10.2210/pdb8w0h/pdb](https://doi.org/10.2210/pdb8w0h/pdb) |  |
| [8W0J](https://www.rcsb.org/structure/8W0J) | [10.2210/pdb8w0j/pdb](https://doi.org/10.2210/pdb8w0j/pdb) |  |
| [8W0L](https://www.rcsb.org/structure/8W0L) | [10.2210/pdb8w0l/pdb](https://doi.org/10.2210/pdb8w0l/pdb) |  |
| [8W0M](https://www.rcsb.org/structure/8W0M) | [10.2210/pdb8w0m/pdb](https://doi.org/10.2210/pdb8w0m/pdb) |  |
| [8W21](https://www.rcsb.org/structure/8W21) | [10.2210/pdb8w21/pdb](https://doi.org/10.2210/pdb8w21/pdb) |  |
| [8W9K](https://www.rcsb.org/structure/8W9K) | [10.2210/pdb8w9k/pdb](https://doi.org/10.2210/pdb8w9k/pdb) | [10.1111/febs.17296](https://doi.org/10.1111/febs.17296) |
| [8WAI](https://www.rcsb.org/structure/8WAI) | [10.2210/pdb8wai/pdb](https://doi.org/10.2210/pdb8wai/pdb) | [10.1111/febs.17296](https://doi.org/10.1111/febs.17296) |
| [8WN6](https://www.rcsb.org/structure/8WN6) | [10.2210/pdb8wn6/pdb](https://doi.org/10.2210/pdb8wn6/pdb) | [10.1016/j.jbc.2026.111293](https://doi.org/10.1016/j.jbc.2026.111293) |
| [8WNA](https://www.rcsb.org/structure/8WNA) | [10.2210/pdb8wna/pdb](https://doi.org/10.2210/pdb8wna/pdb) | [10.1016/j.jbc.2026.111293](https://doi.org/10.1016/j.jbc.2026.111293) |
| [8WQZ](https://www.rcsb.org/structure/8WQZ) | [10.2210/pdb8wqz/pdb](https://doi.org/10.2210/pdb8wqz/pdb) | [10.1093/bulcsj/uoag023](https://doi.org/10.1093/bulcsj/uoag023) |
| [8X1K](https://www.rcsb.org/structure/8X1K) | [10.2210/pdb8x1k/pdb](https://doi.org/10.2210/pdb8x1k/pdb) |  |
| [8XBN](https://www.rcsb.org/structure/8XBN) | [10.2210/pdb8xbn/pdb](https://doi.org/10.2210/pdb8xbn/pdb) | [10.1002/pro.70828](https://doi.org/10.1002/pro.70828) |
| [8XJ5](https://www.rcsb.org/structure/8XJ5) | [10.2210/pdb8xj5/pdb](https://doi.org/10.2210/pdb8xj5/pdb) | [10.1002/pro.70828](https://doi.org/10.1002/pro.70828) |
| [8XWX](https://www.rcsb.org/structure/8XWX) | [10.2210/pdb8xwx/pdb](https://doi.org/10.2210/pdb8xwx/pdb) | [10.1038/s42003-025-08625-4](https://doi.org/10.1038/s42003-025-08625-4) |
| [8YJO](https://www.rcsb.org/structure/8YJO) | [10.2210/pdb8yjo/pdb](https://doi.org/10.2210/pdb8yjo/pdb) | [10.1021/jacs.4c07718](https://doi.org/10.1021/jacs.4c07718) |
| [8ZUP](https://www.rcsb.org/structure/8ZUP) | [10.2210/pdb8zup/pdb](https://doi.org/10.2210/pdb8zup/pdb) | [10.1038/s41598-024-73696-y](https://doi.org/10.1038/s41598-024-73696-y) |
| [8ZUQ](https://www.rcsb.org/structure/8ZUQ) | [10.2210/pdb8zuq/pdb](https://doi.org/10.2210/pdb8zuq/pdb) | [10.1038/s41598-024-73696-y](https://doi.org/10.1038/s41598-024-73696-y) |
| [8ZUR](https://www.rcsb.org/structure/8ZUR) | [10.2210/pdb8zur/pdb](https://doi.org/10.2210/pdb8zur/pdb) | [10.1038/s41598-024-73696-y](https://doi.org/10.1038/s41598-024-73696-y) |
| [8ZUS](https://www.rcsb.org/structure/8ZUS) | [10.2210/pdb8zus/pdb](https://doi.org/10.2210/pdb8zus/pdb) | [10.1038/s41598-024-73696-y](https://doi.org/10.1038/s41598-024-73696-y) |
| [8ZUT](https://www.rcsb.org/structure/8ZUT) | [10.2210/pdb8zut/pdb](https://doi.org/10.2210/pdb8zut/pdb) | [10.1038/s41598-024-73696-y](https://doi.org/10.1038/s41598-024-73696-y) |
| [9AV6](https://www.rcsb.org/structure/9AV6) | [10.2210/pdb9av6/pdb](https://doi.org/10.2210/pdb9av6/pdb) |  |
| [9AV7](https://www.rcsb.org/structure/9AV7) | [10.2210/pdb9av7/pdb](https://doi.org/10.2210/pdb9av7/pdb) |  |
| [9AZZ](https://www.rcsb.org/structure/9AZZ) | [10.2210/pdb9azz/pdb](https://doi.org/10.2210/pdb9azz/pdb) |  |
| [9B0M](https://www.rcsb.org/structure/9B0M) | [10.2210/pdb9b0m/pdb](https://doi.org/10.2210/pdb9b0m/pdb) | [10.1107/S2053230X26003870](https://doi.org/10.1107/S2053230X26003870) |
| [9B1Z](https://www.rcsb.org/structure/9B1Z) | [10.2210/pdb9b1z/pdb](https://doi.org/10.2210/pdb9b1z/pdb) |  |
| [9B20](https://www.rcsb.org/structure/9B20) | [10.2210/pdb9b20/pdb](https://doi.org/10.2210/pdb9b20/pdb) |  |
| [9B21](https://www.rcsb.org/structure/9B21) | [10.2210/pdb9b21/pdb](https://doi.org/10.2210/pdb9b21/pdb) |  |
| [9B4P](https://www.rcsb.org/structure/9B4P) | [10.2210/pdb9b4p/pdb](https://doi.org/10.2210/pdb9b4p/pdb) | [10.1126/science.adp3025](https://doi.org/10.1126/science.adp3025) |
| [9B7C](https://www.rcsb.org/structure/9B7C) | [10.2210/pdb9b7c/pdb](https://doi.org/10.2210/pdb9b7c/pdb) | [10.1126/sciadv.adj2921](https://doi.org/10.1126/sciadv.adj2921) |
| [9B7I](https://www.rcsb.org/structure/9B7I) | [10.2210/pdb9b7i/pdb](https://doi.org/10.2210/pdb9b7i/pdb) | [10.1128/jvi.00453-25](https://doi.org/10.1128/jvi.00453-25) |
| [9BJA](https://www.rcsb.org/structure/9BJA) | [10.2210/pdb9bja/pdb](https://doi.org/10.2210/pdb9bja/pdb) | [10.1021/acs.jmedchem.4c01408](https://doi.org/10.1021/acs.jmedchem.4c01408) |
| [9BJL](https://www.rcsb.org/structure/9BJL) | [10.2210/pdb9bjl/pdb](https://doi.org/10.2210/pdb9bjl/pdb) |  |
| [9BKW](https://www.rcsb.org/structure/9BKW) | [10.2210/pdb9bkw/pdb](https://doi.org/10.2210/pdb9bkw/pdb) | [10.1016/j.biochi.2025.11.011](https://doi.org/10.1016/j.biochi.2025.11.011) |
| [9BKY](https://www.rcsb.org/structure/9BKY) | [10.2210/pdb9bky/pdb](https://doi.org/10.2210/pdb9bky/pdb) |  |
| [9BKZ](https://www.rcsb.org/structure/9BKZ) | [10.2210/pdb9bkz/pdb](https://doi.org/10.2210/pdb9bkz/pdb) |  |
| [9BN9](https://www.rcsb.org/structure/9BN9) | [10.2210/pdb9bn9/pdb](https://doi.org/10.2210/pdb9bn9/pdb) |  |
| [9BPN](https://www.rcsb.org/structure/9BPN) | [10.2210/pdb9bpn/pdb](https://doi.org/10.2210/pdb9bpn/pdb) | [10.1038/s41467-025-62150-w](https://doi.org/10.1038/s41467-025-62150-w) |
| [9BU4](https://www.rcsb.org/structure/9BU4) | [10.2210/pdb9bu4/pdb](https://doi.org/10.2210/pdb9bu4/pdb) | [10.1038/s41467-025-62150-w](https://doi.org/10.1038/s41467-025-62150-w) |
| [9BZ4](https://www.rcsb.org/structure/9BZ4) | [10.2210/pdb9bz4/pdb](https://doi.org/10.2210/pdb9bz4/pdb) | [10.1073/pnas.2418433122](https://doi.org/10.1073/pnas.2418433122) |
| [9C14](https://www.rcsb.org/structure/9C14) | [10.2210/pdb9c14/pdb](https://doi.org/10.2210/pdb9c14/pdb) | [10.1016/j.jbc.2025.110480](https://doi.org/10.1016/j.jbc.2025.110480) |
| [9C16](https://www.rcsb.org/structure/9C16) | [10.2210/pdb9c16/pdb](https://doi.org/10.2210/pdb9c16/pdb) | [10.1038/s41467-025-58497-9](https://doi.org/10.1038/s41467-025-58497-9) |
| [9C17](https://www.rcsb.org/structure/9C17) | [10.2210/pdb9c17/pdb](https://doi.org/10.2210/pdb9c17/pdb) | [10.1038/s41467-025-58497-9](https://doi.org/10.1038/s41467-025-58497-9) |
| [9C74](https://www.rcsb.org/structure/9C74) | [10.2210/pdb9c74/pdb](https://doi.org/10.2210/pdb9c74/pdb) | [10.1039/d4ra05058d](https://doi.org/10.1039/d4ra05058d) |
| [9C89](https://www.rcsb.org/structure/9C89) | [10.2210/pdb9c89/pdb](https://doi.org/10.2210/pdb9c89/pdb) |  |
| [9CD8](https://www.rcsb.org/structure/9CD8) | [10.2210/pdb9cd8/pdb](https://doi.org/10.2210/pdb9cd8/pdb) | [10.1038/s41467-025-64183-7](https://doi.org/10.1038/s41467-025-64183-7) |
| [9CIH](https://www.rcsb.org/structure/9CIH) | [10.2210/pdb9cih/pdb](https://doi.org/10.2210/pdb9cih/pdb) | [10.1021/acs.biochem.4c00387](https://doi.org/10.1021/acs.biochem.4c00387) |
| [9CJ9](https://www.rcsb.org/structure/9CJ9) | [10.2210/pdb9cj9/pdb](https://doi.org/10.2210/pdb9cj9/pdb) | [10.1021/acs.biochem.4c00387](https://doi.org/10.1021/acs.biochem.4c00387) |
| [9CKX](https://www.rcsb.org/structure/9CKX) | [10.2210/pdb9ckx/pdb](https://doi.org/10.2210/pdb9ckx/pdb) | [10.1101/2024.07.10.602902](https://doi.org/10.1101/2024.07.10.602902) |
| [9CN2](https://www.rcsb.org/structure/9CN2) | [10.2210/pdb9cn2/pdb](https://doi.org/10.2210/pdb9cn2/pdb) | [10.1128/jvi.01619-24](https://doi.org/10.1128/jvi.01619-24) |
| [9COZ](https://www.rcsb.org/structure/9COZ) | [10.2210/pdb9coz/pdb](https://doi.org/10.2210/pdb9coz/pdb) |  |
| [9CUN](https://www.rcsb.org/structure/9CUN) | [10.2210/pdb9cun/pdb](https://doi.org/10.2210/pdb9cun/pdb) | [10.1021/acsomega.4c07964](https://doi.org/10.1021/acsomega.4c07964) |
| [9CWL](https://www.rcsb.org/structure/9CWL) | [10.2210/pdb9cwl/pdb](https://doi.org/10.2210/pdb9cwl/pdb) |  |
| [9D6W](https://www.rcsb.org/structure/9D6W) | [10.2210/pdb9d6w/pdb](https://doi.org/10.2210/pdb9d6w/pdb) |  |
| [9D6X](https://www.rcsb.org/structure/9D6X) | [10.2210/pdb9d6x/pdb](https://doi.org/10.2210/pdb9d6x/pdb) |  |
| [9D6Y](https://www.rcsb.org/structure/9D6Y) | [10.2210/pdb9d6y/pdb](https://doi.org/10.2210/pdb9d6y/pdb) |  |
| [9D6Z](https://www.rcsb.org/structure/9D6Z) | [10.2210/pdb9d6z/pdb](https://doi.org/10.2210/pdb9d6z/pdb) |  |
| [9D71](https://www.rcsb.org/structure/9D71) | [10.2210/pdb9d71/pdb](https://doi.org/10.2210/pdb9d71/pdb) |  |
| [9D8S](https://www.rcsb.org/structure/9D8S) | [10.2210/pdb9d8s/pdb](https://doi.org/10.2210/pdb9d8s/pdb) | [10.1093/infdis/jiag242](https://doi.org/10.1093/infdis/jiag242) |
| [9D9K](https://www.rcsb.org/structure/9D9K) | [10.2210/pdb9d9k/pdb](https://doi.org/10.2210/pdb9d9k/pdb) |  |
| [9D9M](https://www.rcsb.org/structure/9D9M) | [10.2210/pdb9d9m/pdb](https://doi.org/10.2210/pdb9d9m/pdb) |  |
| [9DBT](https://www.rcsb.org/structure/9DBT) | [10.2210/pdb9dbt/pdb](https://doi.org/10.2210/pdb9dbt/pdb) | [10.1038/s41467-025-65203-2](https://doi.org/10.1038/s41467-025-65203-2) |
| [9DQM](https://www.rcsb.org/structure/9DQM) | [10.2210/pdb9dqm/pdb](https://doi.org/10.2210/pdb9dqm/pdb) |  |
| [9DQW](https://www.rcsb.org/structure/9DQW) | [10.2210/pdb9dqw/pdb](https://doi.org/10.2210/pdb9dqw/pdb) |  |
| [9DR5](https://www.rcsb.org/structure/9DR5) | [10.2210/pdb9dr5/pdb](https://doi.org/10.2210/pdb9dr5/pdb) |  |
| [9DR6](https://www.rcsb.org/structure/9DR6) | [10.2210/pdb9dr6/pdb](https://doi.org/10.2210/pdb9dr6/pdb) |  |
| [9DR8](https://www.rcsb.org/structure/9DR8) | [10.2210/pdb9dr8/pdb](https://doi.org/10.2210/pdb9dr8/pdb) |  |
| [9DRA](https://www.rcsb.org/structure/9DRA) | [10.2210/pdb9dra/pdb](https://doi.org/10.2210/pdb9dra/pdb) |  |
| [9DRD](https://www.rcsb.org/structure/9DRD) | [10.2210/pdb9drd/pdb](https://doi.org/10.2210/pdb9drd/pdb) |  |
| [9DRE](https://www.rcsb.org/structure/9DRE) | [10.2210/pdb9dre/pdb](https://doi.org/10.2210/pdb9dre/pdb) |  |
| [9DRF](https://www.rcsb.org/structure/9DRF) | [10.2210/pdb9drf/pdb](https://doi.org/10.2210/pdb9drf/pdb) |  |
| [9DSZ](https://www.rcsb.org/structure/9DSZ) | [10.2210/pdb9dsz/pdb](https://doi.org/10.2210/pdb9dsz/pdb) |  |
| [9DT6](https://www.rcsb.org/structure/9DT6) | [10.2210/pdb9dt6/pdb](https://doi.org/10.2210/pdb9dt6/pdb) |  |
| [9DT7](https://www.rcsb.org/structure/9DT7) | [10.2210/pdb9dt7/pdb](https://doi.org/10.2210/pdb9dt7/pdb) |  |
| [9DT8](https://www.rcsb.org/structure/9DT8) | [10.2210/pdb9dt8/pdb](https://doi.org/10.2210/pdb9dt8/pdb) |  |
| [9DTC](https://www.rcsb.org/structure/9DTC) | [10.2210/pdb9dtc/pdb](https://doi.org/10.2210/pdb9dtc/pdb) |  |
| [9DU6](https://www.rcsb.org/structure/9DU6) | [10.2210/pdb9du6/pdb](https://doi.org/10.2210/pdb9du6/pdb) |  |
| [9DU8](https://www.rcsb.org/structure/9DU8) | [10.2210/pdb9du8/pdb](https://doi.org/10.2210/pdb9du8/pdb) |  |
| [9DU9](https://www.rcsb.org/structure/9DU9) | [10.2210/pdb9du9/pdb](https://doi.org/10.2210/pdb9du9/pdb) |  |
| [9DUA](https://www.rcsb.org/structure/9DUA) | [10.2210/pdb9dua/pdb](https://doi.org/10.2210/pdb9dua/pdb) |  |
| [9DUD](https://www.rcsb.org/structure/9DUD) | [10.2210/pdb9dud/pdb](https://doi.org/10.2210/pdb9dud/pdb) |  |
| [9DUF](https://www.rcsb.org/structure/9DUF) | [10.2210/pdb9duf/pdb](https://doi.org/10.2210/pdb9duf/pdb) |  |
| [9DUG](https://www.rcsb.org/structure/9DUG) | [10.2210/pdb9dug/pdb](https://doi.org/10.2210/pdb9dug/pdb) |  |
| [9E9G](https://www.rcsb.org/structure/9E9G) | [10.2210/pdb9e9g/pdb](https://doi.org/10.2210/pdb9e9g/pdb) | [10.1038/s41467-025-56954-z](https://doi.org/10.1038/s41467-025-56954-z) |
| [9EA8](https://www.rcsb.org/structure/9EA8) | [10.2210/pdb9ea8/pdb](https://doi.org/10.2210/pdb9ea8/pdb) | [10.1038/s41594-025-01696-1](https://doi.org/10.1038/s41594-025-01696-1) |
| [9EAE](https://www.rcsb.org/structure/9EAE) | [10.2210/pdb9eae/pdb](https://doi.org/10.2210/pdb9eae/pdb) | [10.1038/s41594-025-01696-1](https://doi.org/10.1038/s41594-025-01696-1) |
| [9EAV](https://www.rcsb.org/structure/9EAV) | [10.2210/pdb9eav/pdb](https://doi.org/10.2210/pdb9eav/pdb) | [10.1038/s41594-025-01696-1](https://doi.org/10.1038/s41594-025-01696-1) |
| [9EEX](https://www.rcsb.org/structure/9EEX) | [10.2210/pdb9eex/pdb](https://doi.org/10.2210/pdb9eex/pdb) | [10.1002/prot.70013](https://doi.org/10.1002/prot.70013) |
| [9EEY](https://www.rcsb.org/structure/9EEY) | [10.2210/pdb9eey/pdb](https://doi.org/10.2210/pdb9eey/pdb) | [10.1002/prot.70013](https://doi.org/10.1002/prot.70013) |
| [9EEZ](https://www.rcsb.org/structure/9EEZ) | [10.2210/pdb9eez/pdb](https://doi.org/10.2210/pdb9eez/pdb) | [10.1002/prot.70013](https://doi.org/10.1002/prot.70013) |
| [9EKO](https://www.rcsb.org/structure/9EKO) | [10.2210/pdb9eko/pdb](https://doi.org/10.2210/pdb9eko/pdb) |  |
| [9EM1](https://www.rcsb.org/structure/9EM1) | [10.2210/pdb9em1/pdb](https://doi.org/10.2210/pdb9em1/pdb) | [10.7554/eLife.93094](https://doi.org/10.7554/eLife.93094) |
| [9EMI](https://www.rcsb.org/structure/9EMI) | [10.2210/pdb9emi/pdb](https://doi.org/10.2210/pdb9emi/pdb) | [10.1093/nar/gkae1156](https://doi.org/10.1093/nar/gkae1156) |
| [9EN6](https://www.rcsb.org/structure/9EN6) | [10.2210/pdb9en6/pdb](https://doi.org/10.2210/pdb9en6/pdb) | [10.1093/nar/gkae376](https://doi.org/10.1093/nar/gkae376) |
| [9ENH](https://www.rcsb.org/structure/9ENH) | [10.2210/pdb9enh/pdb](https://doi.org/10.2210/pdb9enh/pdb) | [10.1002/1873-3468.15002](https://doi.org/10.1002/1873-3468.15002) |
| [9ENI](https://www.rcsb.org/structure/9ENI) | [10.2210/pdb9eni/pdb](https://doi.org/10.2210/pdb9eni/pdb) | [10.1002/1873-3468.15002](https://doi.org/10.1002/1873-3468.15002) |
| [9ENJ](https://www.rcsb.org/structure/9ENJ) | [10.2210/pdb9enj/pdb](https://doi.org/10.2210/pdb9enj/pdb) | [10.1002/1873-3468.15002](https://doi.org/10.1002/1873-3468.15002) |
| [9ENK](https://www.rcsb.org/structure/9ENK) | [10.2210/pdb9enk/pdb](https://doi.org/10.2210/pdb9enk/pdb) | [10.1002/1873-3468.15002](https://doi.org/10.1002/1873-3468.15002) |
| [9EP5](https://www.rcsb.org/structure/9EP5) | [10.2210/pdb9ep5/pdb](https://doi.org/10.2210/pdb9ep5/pdb) | [10.1107/S2059798325002864](https://doi.org/10.1107/S2059798325002864) |
| [9EP6](https://www.rcsb.org/structure/9EP6) | [10.2210/pdb9ep6/pdb](https://doi.org/10.2210/pdb9ep6/pdb) | [10.1107/S2059798325002864](https://doi.org/10.1107/S2059798325002864) |
| [9ERT](https://www.rcsb.org/structure/9ERT) | [10.2210/pdb9ert/pdb](https://doi.org/10.2210/pdb9ert/pdb) |  |
| [9ERU](https://www.rcsb.org/structure/9ERU) | [10.2210/pdb9eru/pdb](https://doi.org/10.2210/pdb9eru/pdb) |  |
| [9ERW](https://www.rcsb.org/structure/9ERW) | [10.2210/pdb9erw/pdb](https://doi.org/10.2210/pdb9erw/pdb) |  |
| [9ETJ](https://www.rcsb.org/structure/9ETJ) | [10.2210/pdb9etj/pdb](https://doi.org/10.2210/pdb9etj/pdb) |  |
| [9EWK](https://www.rcsb.org/structure/9EWK) | [10.2210/pdb9ewk/pdb](https://doi.org/10.2210/pdb9ewk/pdb) | [10.1107/S2052252524007784](https://doi.org/10.1107/S2052252524007784) |
| [9F7E](https://www.rcsb.org/structure/9F7E) | [10.2210/pdb9f7e/pdb](https://doi.org/10.2210/pdb9f7e/pdb) | [10.1016/j.yjsbx.2025.100132](https://doi.org/10.1016/j.yjsbx.2025.100132) |
| [9FD4](https://www.rcsb.org/structure/9FD4) | [10.2210/pdb9fd4/pdb](https://doi.org/10.2210/pdb9fd4/pdb) | [10.1016/j.jbc.2024.108128](https://doi.org/10.1016/j.jbc.2024.108128) |
| [9FD5](https://www.rcsb.org/structure/9FD5) | [10.2210/pdb9fd5/pdb](https://doi.org/10.2210/pdb9fd5/pdb) | [10.1016/j.jbc.2024.108128](https://doi.org/10.1016/j.jbc.2024.108128) |
| [9FD6](https://www.rcsb.org/structure/9FD6) | [10.2210/pdb9fd6/pdb](https://doi.org/10.2210/pdb9fd6/pdb) | [10.1016/j.jbc.2024.108128](https://doi.org/10.1016/j.jbc.2024.108128) |
| [9FMP](https://www.rcsb.org/structure/9FMP) | [10.2210/pdb9fmp/pdb](https://doi.org/10.2210/pdb9fmp/pdb) |  |
| [9FN2](https://www.rcsb.org/structure/9FN2) | [10.2210/pdb9fn2/pdb](https://doi.org/10.2210/pdb9fn2/pdb) | [10.1038/s41589-024-01808-w](https://doi.org/10.1038/s41589-024-01808-w) |
| [9FVT](https://www.rcsb.org/structure/9FVT) | [10.2210/pdb9fvt/pdb](https://doi.org/10.2210/pdb9fvt/pdb) | [10.1186/s40168-026-02379-9](https://doi.org/10.1186/s40168-026-02379-9) |
| [9G3K](https://www.rcsb.org/structure/9G3K) | [10.2210/pdb9g3k/pdb](https://doi.org/10.2210/pdb9g3k/pdb) | [10.1021/acs.jmedchem.5c00405](https://doi.org/10.1021/acs.jmedchem.5c00405) |
| [9G7J](https://www.rcsb.org/structure/9G7J) | [10.2210/pdb9g7j/pdb](https://doi.org/10.2210/pdb9g7j/pdb) | [10.1038/s41589-025-02055-3](https://doi.org/10.1038/s41589-025-02055-3) |
| [9GES](https://www.rcsb.org/structure/9GES) | [10.2210/pdb9ges/pdb](https://doi.org/10.2210/pdb9ges/pdb) |  |
| [9H0T](https://www.rcsb.org/structure/9H0T) | [10.2210/pdb9h0t/pdb](https://doi.org/10.2210/pdb9h0t/pdb) |  |
| [9H0U](https://www.rcsb.org/structure/9H0U) | [10.2210/pdb9h0u/pdb](https://doi.org/10.2210/pdb9h0u/pdb) |  |
| [9H6E](https://www.rcsb.org/structure/9H6E) | [10.2210/pdb9h6e/pdb](https://doi.org/10.2210/pdb9h6e/pdb) | [10.3389/fpls.2025.1537021](https://doi.org/10.3389/fpls.2025.1537021) |
| [9H6M](https://www.rcsb.org/structure/9H6M) | [10.2210/pdb9h6m/pdb](https://doi.org/10.2210/pdb9h6m/pdb) | [10.1002/adsc.70017](https://doi.org/10.1002/adsc.70017) |
| [9H6N](https://www.rcsb.org/structure/9H6N) | [10.2210/pdb9h6n/pdb](https://doi.org/10.2210/pdb9h6n/pdb) | [10.1002/adsc.70017](https://doi.org/10.1002/adsc.70017) |
| [9HG0](https://www.rcsb.org/structure/9HG0) | [10.2210/pdb9hg0/pdb](https://doi.org/10.2210/pdb9hg0/pdb) | [10.1038/s41467-026-71657-9](https://doi.org/10.1038/s41467-026-71657-9) |
| [9HG1](https://www.rcsb.org/structure/9HG1) | [10.2210/pdb9hg1/pdb](https://doi.org/10.2210/pdb9hg1/pdb) | [10.1038/s41467-026-71657-9](https://doi.org/10.1038/s41467-026-71657-9) |
| [9HG3](https://www.rcsb.org/structure/9HG3) | [10.2210/pdb9hg3/pdb](https://doi.org/10.2210/pdb9hg3/pdb) | [10.1038/s41467-026-71657-9](https://doi.org/10.1038/s41467-026-71657-9) |
| [9HU7](https://www.rcsb.org/structure/9HU7) | [10.2210/pdb9hu7/pdb](https://doi.org/10.2210/pdb9hu7/pdb) | [10.1038/s41557-026-02116-7](https://doi.org/10.1038/s41557-026-02116-7) |
| [9HVX](https://www.rcsb.org/structure/9HVX) | [10.2210/pdb9hvx/pdb](https://doi.org/10.2210/pdb9hvx/pdb) | [10.1038/s41467-025-64701-7](https://doi.org/10.1038/s41467-025-64701-7) |
| [9HW6](https://www.rcsb.org/structure/9HW6) | [10.2210/pdb9hw6/pdb](https://doi.org/10.2210/pdb9hw6/pdb) | [10.1038/s41467-025-64701-7](https://doi.org/10.1038/s41467-025-64701-7) |
| [9I7Z](https://www.rcsb.org/structure/9I7Z) | [10.2210/pdb9i7z/pdb](https://doi.org/10.2210/pdb9i7z/pdb) | [10.1002/anie.202508864](https://doi.org/10.1002/anie.202508864) |
| [9IBB](https://www.rcsb.org/structure/9IBB) | [10.2210/pdb9ibb/pdb](https://doi.org/10.2210/pdb9ibb/pdb) | [10.1107/S1600576725007484](https://doi.org/10.1107/S1600576725007484) |
| [9IF1](https://www.rcsb.org/structure/9IF1) | [10.2210/pdb9if1/pdb](https://doi.org/10.2210/pdb9if1/pdb) | [10.1093/nar/gkaf924](https://doi.org/10.1093/nar/gkaf924) |
| [9J6M](https://www.rcsb.org/structure/9J6M) | [10.2210/pdb9j6m/pdb](https://doi.org/10.2210/pdb9j6m/pdb) | [10.1002/1873-3468.15056](https://doi.org/10.1002/1873-3468.15056) |
| [9J6N](https://www.rcsb.org/structure/9J6N) | [10.2210/pdb9j6n/pdb](https://doi.org/10.2210/pdb9j6n/pdb) | [10.1002/1873-3468.15056](https://doi.org/10.1002/1873-3468.15056) |
| [9KEE](https://www.rcsb.org/structure/9KEE) | [10.2210/pdb9kee/pdb](https://doi.org/10.2210/pdb9kee/pdb) |  |
| [9KEG](https://www.rcsb.org/structure/9KEG) | [10.2210/pdb9keg/pdb](https://doi.org/10.2210/pdb9keg/pdb) |  |
| [9KEH](https://www.rcsb.org/structure/9KEH) | [10.2210/pdb9keh/pdb](https://doi.org/10.2210/pdb9keh/pdb) |  |
| [9KEI](https://www.rcsb.org/structure/9KEI) | [10.2210/pdb9kei/pdb](https://doi.org/10.2210/pdb9kei/pdb) |  |
| [9KEK](https://www.rcsb.org/structure/9KEK) | [10.2210/pdb9kek/pdb](https://doi.org/10.2210/pdb9kek/pdb) |  |
| [9KRW](https://www.rcsb.org/structure/9KRW) | [10.2210/pdb9krw/pdb](https://doi.org/10.2210/pdb9krw/pdb) | [10.1016/j.jbc.2025.110887](https://doi.org/10.1016/j.jbc.2025.110887) |
| [9KWS](https://www.rcsb.org/structure/9KWS) | [10.2210/pdb9kws/pdb](https://doi.org/10.2210/pdb9kws/pdb) | [10.1016/j.jbc.2025.110290](https://doi.org/10.1016/j.jbc.2025.110290) |
| [9KWT](https://www.rcsb.org/structure/9KWT) | [10.2210/pdb9kwt/pdb](https://doi.org/10.2210/pdb9kwt/pdb) | [10.1016/j.jbc.2025.110290](https://doi.org/10.1016/j.jbc.2025.110290) |
| [9KWU](https://www.rcsb.org/structure/9KWU) | [10.2210/pdb9kwu/pdb](https://doi.org/10.2210/pdb9kwu/pdb) | [10.1016/j.jbc.2025.110290](https://doi.org/10.1016/j.jbc.2025.110290) |
| [9KWV](https://www.rcsb.org/structure/9KWV) | [10.2210/pdb9kwv/pdb](https://doi.org/10.2210/pdb9kwv/pdb) | [10.1016/j.jbc.2025.110290](https://doi.org/10.1016/j.jbc.2025.110290) |
| [9LPX](https://www.rcsb.org/structure/9LPX) | [10.2210/pdb9lpx/pdb](https://doi.org/10.2210/pdb9lpx/pdb) | [10.1073/pnas.2502828122](https://doi.org/10.1073/pnas.2502828122) |
| [9M86](https://www.rcsb.org/structure/9M86) | [10.2210/pdb9m86/pdb](https://doi.org/10.2210/pdb9m86/pdb) | [10.1038/s41467-025-63021-0](https://doi.org/10.1038/s41467-025-63021-0) |
| [9MAQ](https://www.rcsb.org/structure/9MAQ) | [10.2210/pdb9maq/pdb](https://doi.org/10.2210/pdb9maq/pdb) | [10.1073/pnas.2518513123](https://doi.org/10.1073/pnas.2518513123) |
| [9MDE](https://www.rcsb.org/structure/9MDE) | [10.2210/pdb9mde/pdb](https://doi.org/10.2210/pdb9mde/pdb) |  |
| [9MDF](https://www.rcsb.org/structure/9MDF) | [10.2210/pdb9mdf/pdb](https://doi.org/10.2210/pdb9mdf/pdb) |  |
| [9MDH](https://www.rcsb.org/structure/9MDH) | [10.2210/pdb9mdh/pdb](https://doi.org/10.2210/pdb9mdh/pdb) |  |
| [9MDT](https://www.rcsb.org/structure/9MDT) | [10.2210/pdb9mdt/pdb](https://doi.org/10.2210/pdb9mdt/pdb) |  |
| [9MEA](https://www.rcsb.org/structure/9MEA) | [10.2210/pdb9mea/pdb](https://doi.org/10.2210/pdb9mea/pdb) |  |
| [9MEC](https://www.rcsb.org/structure/9MEC) | [10.2210/pdb9mec/pdb](https://doi.org/10.2210/pdb9mec/pdb) |  |
| [9MED](https://www.rcsb.org/structure/9MED) | [10.2210/pdb9med/pdb](https://doi.org/10.2210/pdb9med/pdb) |  |
| [9MF3](https://www.rcsb.org/structure/9MF3) | [10.2210/pdb9mf3/pdb](https://doi.org/10.2210/pdb9mf3/pdb) |  |
| [9MF6](https://www.rcsb.org/structure/9MF6) | [10.2210/pdb9mf6/pdb](https://doi.org/10.2210/pdb9mf6/pdb) |  |
| [9MFC](https://www.rcsb.org/structure/9MFC) | [10.2210/pdb9mfc/pdb](https://doi.org/10.2210/pdb9mfc/pdb) |  |
| [9MG7](https://www.rcsb.org/structure/9MG7) | [10.2210/pdb9mg7/pdb](https://doi.org/10.2210/pdb9mg7/pdb) |  |
| [9MG9](https://www.rcsb.org/structure/9MG9) | [10.2210/pdb9mg9/pdb](https://doi.org/10.2210/pdb9mg9/pdb) |  |
| [9MGJ](https://www.rcsb.org/structure/9MGJ) | [10.2210/pdb9mgj/pdb](https://doi.org/10.2210/pdb9mgj/pdb) |  |
| [9MGO](https://www.rcsb.org/structure/9MGO) | [10.2210/pdb9mgo/pdb](https://doi.org/10.2210/pdb9mgo/pdb) |  |
| [9MGV](https://www.rcsb.org/structure/9MGV) | [10.2210/pdb9mgv/pdb](https://doi.org/10.2210/pdb9mgv/pdb) |  |
| [9MGX](https://www.rcsb.org/structure/9MGX) | [10.2210/pdb9mgx/pdb](https://doi.org/10.2210/pdb9mgx/pdb) |  |
| [9MH2](https://www.rcsb.org/structure/9MH2) | [10.2210/pdb9mh2/pdb](https://doi.org/10.2210/pdb9mh2/pdb) |  |
| [9MI2](https://www.rcsb.org/structure/9MI2) | [10.2210/pdb9mi2/pdb](https://doi.org/10.2210/pdb9mi2/pdb) |  |
| [9MI4](https://www.rcsb.org/structure/9MI4) | [10.2210/pdb9mi4/pdb](https://doi.org/10.2210/pdb9mi4/pdb) | [10.1093/infdis/jiag242](https://doi.org/10.1093/infdis/jiag242) |
| [9MI5](https://www.rcsb.org/structure/9MI5) | [10.2210/pdb9mi5/pdb](https://doi.org/10.2210/pdb9mi5/pdb) |  |
| [9MIS](https://www.rcsb.org/structure/9MIS) | [10.2210/pdb9mis/pdb](https://doi.org/10.2210/pdb9mis/pdb) |  |
| [9MIT](https://www.rcsb.org/structure/9MIT) | [10.2210/pdb9mit/pdb](https://doi.org/10.2210/pdb9mit/pdb) |  |
| [9MJQ](https://www.rcsb.org/structure/9MJQ) | [10.2210/pdb9mjq/pdb](https://doi.org/10.2210/pdb9mjq/pdb) |  |
| [9MPY](https://www.rcsb.org/structure/9MPY) | [10.2210/pdb9mpy/pdb](https://doi.org/10.2210/pdb9mpy/pdb) | [10.1016/j.jbc.2025.110606](https://doi.org/10.1016/j.jbc.2025.110606) |
| [9MQ5](https://www.rcsb.org/structure/9MQ5) | [10.2210/pdb9mq5/pdb](https://doi.org/10.2210/pdb9mq5/pdb) | [10.1073/pnas.2503631122](https://doi.org/10.1073/pnas.2503631122) |
| [9MUG](https://www.rcsb.org/structure/9MUG) | [10.2210/pdb9mug/pdb](https://doi.org/10.2210/pdb9mug/pdb) | [10.26508/lsa.202503428](https://doi.org/10.26508/lsa.202503428) |
| [9MYP](https://www.rcsb.org/structure/9MYP) | [10.2210/pdb9myp/pdb](https://doi.org/10.2210/pdb9myp/pdb) | [10.26508/lsa.202503428](https://doi.org/10.26508/lsa.202503428) |
| [9NB0](https://www.rcsb.org/structure/9NB0) | [10.2210/pdb9nb0/pdb](https://doi.org/10.2210/pdb9nb0/pdb) |  |
| [9NDS](https://www.rcsb.org/structure/9NDS) | [10.2210/pdb9nds/pdb](https://doi.org/10.2210/pdb9nds/pdb) | [10.1073/pnas.2505932123](https://doi.org/10.1073/pnas.2505932123) |
| [9NJ0](https://www.rcsb.org/structure/9NJ0) | [10.2210/pdb9nj0/pdb](https://doi.org/10.2210/pdb9nj0/pdb) |  |
| [9NJ1](https://www.rcsb.org/structure/9NJ1) | [10.2210/pdb9nj1/pdb](https://doi.org/10.2210/pdb9nj1/pdb) |  |
| [9NKM](https://www.rcsb.org/structure/9NKM) | [10.2210/pdb9nkm/pdb](https://doi.org/10.2210/pdb9nkm/pdb) | [10.1126/science.adx6931](https://doi.org/10.1126/science.adx6931) |
| [9NKN](https://www.rcsb.org/structure/9NKN) | [10.2210/pdb9nkn/pdb](https://doi.org/10.2210/pdb9nkn/pdb) | [10.1126/science.adx6931](https://doi.org/10.1126/science.adx6931) |
| [9NKR](https://www.rcsb.org/structure/9NKR) | [10.2210/pdb9nkr/pdb](https://doi.org/10.2210/pdb9nkr/pdb) | [10.1126/science.adx6931](https://doi.org/10.1126/science.adx6931) |
| [9NKS](https://www.rcsb.org/structure/9NKS) | [10.2210/pdb9nks/pdb](https://doi.org/10.2210/pdb9nks/pdb) | [10.1126/science.adx6931](https://doi.org/10.1126/science.adx6931) |
| [9NMU](https://www.rcsb.org/structure/9NMU) | [10.2210/pdb9nmu/pdb](https://doi.org/10.2210/pdb9nmu/pdb) | [10.1126/science.adx3162](https://doi.org/10.1126/science.adx3162) |
| [9NMV](https://www.rcsb.org/structure/9NMV) | [10.2210/pdb9nmv/pdb](https://doi.org/10.2210/pdb9nmv/pdb) | [10.1126/science.adx3162](https://doi.org/10.1126/science.adx3162) |
| [9NMW](https://www.rcsb.org/structure/9NMW) | [10.2210/pdb9nmw/pdb](https://doi.org/10.2210/pdb9nmw/pdb) | [10.1126/science.adx3162](https://doi.org/10.1126/science.adx3162) |
| [9NMX](https://www.rcsb.org/structure/9NMX) | [10.2210/pdb9nmx/pdb](https://doi.org/10.2210/pdb9nmx/pdb) | [10.1126/science.adx3162](https://doi.org/10.1126/science.adx3162) |
| [9NMY](https://www.rcsb.org/structure/9NMY) | [10.2210/pdb9nmy/pdb](https://doi.org/10.2210/pdb9nmy/pdb) | [10.1126/science.adx3162](https://doi.org/10.1126/science.adx3162) |
| [9NSR](https://www.rcsb.org/structure/9NSR) | [10.2210/pdb9nsr/pdb](https://doi.org/10.2210/pdb9nsr/pdb) |  |
| [9NTR](https://www.rcsb.org/structure/9NTR) | [10.2210/pdb9ntr/pdb](https://doi.org/10.2210/pdb9ntr/pdb) | [10.1093/infdis/jiag242](https://doi.org/10.1093/infdis/jiag242) |
| [9NTS](https://www.rcsb.org/structure/9NTS) | [10.2210/pdb9nts/pdb](https://doi.org/10.2210/pdb9nts/pdb) |  |
| [9NTX](https://www.rcsb.org/structure/9NTX) | [10.2210/pdb9ntx/pdb](https://doi.org/10.2210/pdb9ntx/pdb) | [10.1093/infdis/jiag242](https://doi.org/10.1093/infdis/jiag242) |
| [9NTY](https://www.rcsb.org/structure/9NTY) | [10.2210/pdb9nty/pdb](https://doi.org/10.2210/pdb9nty/pdb) |  |
| [9NTZ](https://www.rcsb.org/structure/9NTZ) | [10.2210/pdb9ntz/pdb](https://doi.org/10.2210/pdb9ntz/pdb) |  |
| [9NU0](https://www.rcsb.org/structure/9NU0) | [10.2210/pdb9nu0/pdb](https://doi.org/10.2210/pdb9nu0/pdb) |  |
| [9NV5](https://www.rcsb.org/structure/9NV5) | [10.2210/pdb9nv5/pdb](https://doi.org/10.2210/pdb9nv5/pdb) |  |
| [9O66](https://www.rcsb.org/structure/9O66) | [10.2210/pdb9o66/pdb](https://doi.org/10.2210/pdb9o66/pdb) |  |
| [9O68](https://www.rcsb.org/structure/9O68) | [10.2210/pdb9o68/pdb](https://doi.org/10.2210/pdb9o68/pdb) |  |
| [9O7P](https://www.rcsb.org/structure/9O7P) | [10.2210/pdb9o7p/pdb](https://doi.org/10.2210/pdb9o7p/pdb) |  |
| [9O7Q](https://www.rcsb.org/structure/9O7Q) | [10.2210/pdb9o7q/pdb](https://doi.org/10.2210/pdb9o7q/pdb) |  |
| [9O7R](https://www.rcsb.org/structure/9O7R) | [10.2210/pdb9o7r/pdb](https://doi.org/10.2210/pdb9o7r/pdb) |  |
| [9O8J](https://www.rcsb.org/structure/9O8J) | [10.2210/pdb9o8j/pdb](https://doi.org/10.2210/pdb9o8j/pdb) |  |
| [9O8N](https://www.rcsb.org/structure/9O8N) | [10.2210/pdb9o8n/pdb](https://doi.org/10.2210/pdb9o8n/pdb) |  |
| [9O8Y](https://www.rcsb.org/structure/9O8Y) | [10.2210/pdb9o8y/pdb](https://doi.org/10.2210/pdb9o8y/pdb) |  |
| [9O90](https://www.rcsb.org/structure/9O90) | [10.2210/pdb9o90/pdb](https://doi.org/10.2210/pdb9o90/pdb) |  |
| [9O9R](https://www.rcsb.org/structure/9O9R) | [10.2210/pdb9o9r/pdb](https://doi.org/10.2210/pdb9o9r/pdb) |  |
| [9OAI](https://www.rcsb.org/structure/9OAI) | [10.2210/pdb9oai/pdb](https://doi.org/10.2210/pdb9oai/pdb) |  |
| [9OAK](https://www.rcsb.org/structure/9OAK) | [10.2210/pdb9oak/pdb](https://doi.org/10.2210/pdb9oak/pdb) |  |
| [9OAN](https://www.rcsb.org/structure/9OAN) | [10.2210/pdb9oan/pdb](https://doi.org/10.2210/pdb9oan/pdb) |  |
| [9OB9](https://www.rcsb.org/structure/9OB9) | [10.2210/pdb9ob9/pdb](https://doi.org/10.2210/pdb9ob9/pdb) |  |
| [9OBA](https://www.rcsb.org/structure/9OBA) | [10.2210/pdb9oba/pdb](https://doi.org/10.2210/pdb9oba/pdb) |  |
| [9OBC](https://www.rcsb.org/structure/9OBC) | [10.2210/pdb9obc/pdb](https://doi.org/10.2210/pdb9obc/pdb) |  |
| [9OD6](https://www.rcsb.org/structure/9OD6) | [10.2210/pdb9od6/pdb](https://doi.org/10.2210/pdb9od6/pdb) |  |
| [9OFX](https://www.rcsb.org/structure/9OFX) | [10.2210/pdb9ofx/pdb](https://doi.org/10.2210/pdb9ofx/pdb) | [10.2174/0109298665417324250929120040](https://doi.org/10.2174/0109298665417324250929120040) |
| [9OJ3](https://www.rcsb.org/structure/9OJ3) | [10.2210/pdb9oj3/pdb](https://doi.org/10.2210/pdb9oj3/pdb) | [10.1107/S1600577525004205](https://doi.org/10.1107/S1600577525004205) |
| [9OM8](https://www.rcsb.org/structure/9OM8) | [10.2210/pdb9om8/pdb](https://doi.org/10.2210/pdb9om8/pdb) |  |
| [9P1H](https://www.rcsb.org/structure/9P1H) | [10.2210/pdb9p1h/pdb](https://doi.org/10.2210/pdb9p1h/pdb) | [10.3390/biom15091274](https://doi.org/10.3390/biom15091274) |
| [9P6A](https://www.rcsb.org/structure/9P6A) | [10.2210/pdb9p6a/pdb](https://doi.org/10.2210/pdb9p6a/pdb) | [10.1038/s41467-025-66884-5](https://doi.org/10.1038/s41467-025-66884-5) |
| [9P74](https://www.rcsb.org/structure/9P74) | [10.2210/pdb9p74/pdb](https://doi.org/10.2210/pdb9p74/pdb) | [10.1371/journal.ppat.1014322](https://doi.org/10.1371/journal.ppat.1014322) |
| [9P75](https://www.rcsb.org/structure/9P75) | [10.2210/pdb9p75/pdb](https://doi.org/10.2210/pdb9p75/pdb) | [10.1371/journal.ppat.1014322](https://doi.org/10.1371/journal.ppat.1014322) |
| [9P8Z](https://www.rcsb.org/structure/9P8Z) | [10.2210/pdb9p8z/pdb](https://doi.org/10.2210/pdb9p8z/pdb) |  |
| [9PBG](https://www.rcsb.org/structure/9PBG) | [10.2210/pdb9pbg/pdb](https://doi.org/10.2210/pdb9pbg/pdb) | [10.1038/s41587-026-03128-x](https://doi.org/10.1038/s41587-026-03128-x) |
| [9PBH](https://www.rcsb.org/structure/9PBH) | [10.2210/pdb9pbh/pdb](https://doi.org/10.2210/pdb9pbh/pdb) | [10.1038/s41587-026-03128-x](https://doi.org/10.1038/s41587-026-03128-x) |
| [9PBN](https://www.rcsb.org/structure/9PBN) | [10.2210/pdb9pbn/pdb](https://doi.org/10.2210/pdb9pbn/pdb) | [10.1038/s41467-026-68588-w](https://doi.org/10.1038/s41467-026-68588-w) |
| [9PBX](https://www.rcsb.org/structure/9PBX) | [10.2210/pdb9pbx/pdb](https://doi.org/10.2210/pdb9pbx/pdb) | [10.1038/s41467-026-68588-w](https://doi.org/10.1038/s41467-026-68588-w) |
| [9PFY](https://www.rcsb.org/structure/9PFY) | [10.2210/pdb9pfy/pdb](https://doi.org/10.2210/pdb9pfy/pdb) |  |
| [9PG0](https://www.rcsb.org/structure/9PG0) | [10.2210/pdb9pg0/pdb](https://doi.org/10.2210/pdb9pg0/pdb) |  |
| [9PG6](https://www.rcsb.org/structure/9PG6) | [10.2210/pdb9pg6/pdb](https://doi.org/10.2210/pdb9pg6/pdb) |  |
| [9PGQ](https://www.rcsb.org/structure/9PGQ) | [10.2210/pdb9pgq/pdb](https://doi.org/10.2210/pdb9pgq/pdb) |  |
| [9PL2](https://www.rcsb.org/structure/9PL2) | [10.2210/pdb9pl2/pdb](https://doi.org/10.2210/pdb9pl2/pdb) |  |
| [9PMN](https://www.rcsb.org/structure/9PMN) | [10.2210/pdb9pmn/pdb](https://doi.org/10.2210/pdb9pmn/pdb) |  |
| [9PQF](https://www.rcsb.org/structure/9PQF) | [10.2210/pdb9pqf/pdb](https://doi.org/10.2210/pdb9pqf/pdb) | [10.1371/journal.ppat.1013997](https://doi.org/10.1371/journal.ppat.1013997) |
| [9PUO](https://www.rcsb.org/structure/9PUO) | [10.2210/pdb9puo/pdb](https://doi.org/10.2210/pdb9puo/pdb) | [10.1126/sciadv.ady7904](https://doi.org/10.1126/sciadv.ady7904) |
| [9PYV](https://www.rcsb.org/structure/9PYV) | [10.2210/pdb9pyv/pdb](https://doi.org/10.2210/pdb9pyv/pdb) |  |
| [9Q5G](https://www.rcsb.org/structure/9Q5G) | [10.2210/pdb9q5g/pdb](https://doi.org/10.2210/pdb9q5g/pdb) | [10.1021/acs.jmedchem.5c02680](https://doi.org/10.1021/acs.jmedchem.5c02680) |
| [9Q5X](https://www.rcsb.org/structure/9Q5X) | [10.2210/pdb9q5x/pdb](https://doi.org/10.2210/pdb9q5x/pdb) | [10.1021/acs.jmedchem.5c02680](https://doi.org/10.1021/acs.jmedchem.5c02680) |
| [9Q5Y](https://www.rcsb.org/structure/9Q5Y) | [10.2210/pdb9q5y/pdb](https://doi.org/10.2210/pdb9q5y/pdb) | [10.1021/acs.jmedchem.5c02680](https://doi.org/10.1021/acs.jmedchem.5c02680) |
| [9Q5Z](https://www.rcsb.org/structure/9Q5Z) | [10.2210/pdb9q5z/pdb](https://doi.org/10.2210/pdb9q5z/pdb) | [10.1021/acs.jmedchem.5c02680](https://doi.org/10.1021/acs.jmedchem.5c02680) |
| [9Q62](https://www.rcsb.org/structure/9Q62) | [10.2210/pdb9q62/pdb](https://doi.org/10.2210/pdb9q62/pdb) | [10.1021/acs.jmedchem.5c02680](https://doi.org/10.1021/acs.jmedchem.5c02680) |
| [9Q64](https://www.rcsb.org/structure/9Q64) | [10.2210/pdb9q64/pdb](https://doi.org/10.2210/pdb9q64/pdb) | [10.1021/acs.jmedchem.5c02680](https://doi.org/10.1021/acs.jmedchem.5c02680) |
| [9Q65](https://www.rcsb.org/structure/9Q65) | [10.2210/pdb9q65/pdb](https://doi.org/10.2210/pdb9q65/pdb) | [10.1021/acs.jmedchem.5c02680](https://doi.org/10.1021/acs.jmedchem.5c02680) |
| [9Q6I](https://www.rcsb.org/structure/9Q6I) | [10.2210/pdb9q6i/pdb](https://doi.org/10.2210/pdb9q6i/pdb) | [10.1021/acs.jmedchem.5c02680](https://doi.org/10.1021/acs.jmedchem.5c02680) |
| [9Q6J](https://www.rcsb.org/structure/9Q6J) | [10.2210/pdb9q6j/pdb](https://doi.org/10.2210/pdb9q6j/pdb) | [10.1021/acs.jmedchem.5c02680](https://doi.org/10.1021/acs.jmedchem.5c02680) |
| [9Q6K](https://www.rcsb.org/structure/9Q6K) | [10.2210/pdb9q6k/pdb](https://doi.org/10.2210/pdb9q6k/pdb) | [10.1021/acs.jmedchem.5c02680](https://doi.org/10.1021/acs.jmedchem.5c02680) |
| [9Q6L](https://www.rcsb.org/structure/9Q6L) | [10.2210/pdb9q6l/pdb](https://doi.org/10.2210/pdb9q6l/pdb) | [10.1021/acs.jmedchem.5c02680](https://doi.org/10.1021/acs.jmedchem.5c02680) |
| [9Q6X](https://www.rcsb.org/structure/9Q6X) | [10.2210/pdb9q6x/pdb](https://doi.org/10.2210/pdb9q6x/pdb) | [10.1021/acs.jmedchem.5c02680](https://doi.org/10.1021/acs.jmedchem.5c02680) |
| [9QBS](https://www.rcsb.org/structure/9QBS) | [10.2210/pdb9qbs/pdb](https://doi.org/10.2210/pdb9qbs/pdb) | [10.1038/s41589-026-02237-7](https://doi.org/10.1038/s41589-026-02237-7) |
| [9QBT](https://www.rcsb.org/structure/9QBT) | [10.2210/pdb9qbt/pdb](https://doi.org/10.2210/pdb9qbt/pdb) | [10.1038/s41589-026-02237-7](https://doi.org/10.1038/s41589-026-02237-7) |
| [9QCY](https://www.rcsb.org/structure/9QCY) | [10.2210/pdb9qcy/pdb](https://doi.org/10.2210/pdb9qcy/pdb) | [10.3390/biom15070944](https://doi.org/10.3390/biom15070944) |
| [9QHA](https://www.rcsb.org/structure/9QHA) | [10.2210/pdb9qha/pdb](https://doi.org/10.2210/pdb9qha/pdb) |  |
| [9QLK](https://www.rcsb.org/structure/9QLK) | [10.2210/pdb9qlk/pdb](https://doi.org/10.2210/pdb9qlk/pdb) | [10.1002/cbic.70430](https://doi.org/10.1002/cbic.70430) |
| [9QM0](https://www.rcsb.org/structure/9QM0) | [10.2210/pdb9qm0/pdb](https://doi.org/10.2210/pdb9qm0/pdb) | [10.1021/acscatal.5c02382](https://doi.org/10.1021/acscatal.5c02382) |
| [9QM1](https://www.rcsb.org/structure/9QM1) | [10.2210/pdb9qm1/pdb](https://doi.org/10.2210/pdb9qm1/pdb) | [10.1021/acscatal.5c02382](https://doi.org/10.1021/acscatal.5c02382) |
| [9QM9](https://www.rcsb.org/structure/9QM9) | [10.2210/pdb9qm9/pdb](https://doi.org/10.2210/pdb9qm9/pdb) | [10.1016/j.str.2025.11.003](https://doi.org/10.1016/j.str.2025.11.003) |
| [9QN7](https://www.rcsb.org/structure/9QN7) | [10.2210/pdb9qn7/pdb](https://doi.org/10.2210/pdb9qn7/pdb) | [10.1083/jcb.202503155](https://doi.org/10.1083/jcb.202503155) |
| [9QVU](https://www.rcsb.org/structure/9QVU) | [10.2210/pdb9qvu/pdb](https://doi.org/10.2210/pdb9qvu/pdb) | [10.1016/j.jbc.2026.111307](https://doi.org/10.1016/j.jbc.2026.111307) |
| [9QYI](https://www.rcsb.org/structure/9QYI) | [10.2210/pdb9qyi/pdb](https://doi.org/10.2210/pdb9qyi/pdb) |  |
| [9QYJ](https://www.rcsb.org/structure/9QYJ) | [10.2210/pdb9qyj/pdb](https://doi.org/10.2210/pdb9qyj/pdb) |  |
| [9RCU](https://www.rcsb.org/structure/9RCU) | [10.2210/pdb9rcu/pdb](https://doi.org/10.2210/pdb9rcu/pdb) | [10.1038/s41586-026-10394-x](https://doi.org/10.1038/s41586-026-10394-x) |
| [9RJT](https://www.rcsb.org/structure/9RJT) | [10.2210/pdb9rjt/pdb](https://doi.org/10.2210/pdb9rjt/pdb) | [10.1002/anie.202526133](https://doi.org/10.1002/anie.202526133) |
| [9RJU](https://www.rcsb.org/structure/9RJU) | [10.2210/pdb9rju/pdb](https://doi.org/10.2210/pdb9rju/pdb) | [10.1002/anie.202526133](https://doi.org/10.1002/anie.202526133) |
| [9RJW](https://www.rcsb.org/structure/9RJW) | [10.2210/pdb9rjw/pdb](https://doi.org/10.2210/pdb9rjw/pdb) | [10.1002/anie.202526133](https://doi.org/10.1002/anie.202526133) |
| [9RJX](https://www.rcsb.org/structure/9RJX) | [10.2210/pdb9rjx/pdb](https://doi.org/10.2210/pdb9rjx/pdb) | [10.1002/anie.202526133](https://doi.org/10.1002/anie.202526133) |
| [9RJY](https://www.rcsb.org/structure/9RJY) | [10.2210/pdb9rjy/pdb](https://doi.org/10.2210/pdb9rjy/pdb) | [10.1002/anie.202526133](https://doi.org/10.1002/anie.202526133) |
| [9RJZ](https://www.rcsb.org/structure/9RJZ) | [10.2210/pdb9rjz/pdb](https://doi.org/10.2210/pdb9rjz/pdb) | [10.1002/anie.202526133](https://doi.org/10.1002/anie.202526133) |
| [9RK0](https://www.rcsb.org/structure/9RK0) | [10.2210/pdb9rk0/pdb](https://doi.org/10.2210/pdb9rk0/pdb) | [10.1002/anie.202526133](https://doi.org/10.1002/anie.202526133) |
| [9RK1](https://www.rcsb.org/structure/9RK1) | [10.2210/pdb9rk1/pdb](https://doi.org/10.2210/pdb9rk1/pdb) | [10.1002/anie.202526133](https://doi.org/10.1002/anie.202526133) |
| [9RLQ](https://www.rcsb.org/structure/9RLQ) | [10.2210/pdb9rlq/pdb](https://doi.org/10.2210/pdb9rlq/pdb) | [10.1016/j.ejmech.2025.118111](https://doi.org/10.1016/j.ejmech.2025.118111) |
| [9RLS](https://www.rcsb.org/structure/9RLS) | [10.2210/pdb9rls/pdb](https://doi.org/10.2210/pdb9rls/pdb) | [10.1016/j.ejmech.2025.118111](https://doi.org/10.1016/j.ejmech.2025.118111) |
| [9RP2](https://www.rcsb.org/structure/9RP2) | [10.2210/pdb9rp2/pdb](https://doi.org/10.2210/pdb9rp2/pdb) | [10.1002/pro.70312](https://doi.org/10.1002/pro.70312) |
| [9RZZ](https://www.rcsb.org/structure/9RZZ) | [10.2210/pdb9rzz/pdb](https://doi.org/10.2210/pdb9rzz/pdb) | [10.1016/j.bioorg.2025.109024](https://doi.org/10.1016/j.bioorg.2025.109024) |
| [9S01](https://www.rcsb.org/structure/9S01) | [10.2210/pdb9s01/pdb](https://doi.org/10.2210/pdb9s01/pdb) | [10.1016/j.bioorg.2025.109024](https://doi.org/10.1016/j.bioorg.2025.109024) |
| [9S04](https://www.rcsb.org/structure/9S04) | [10.2210/pdb9s04/pdb](https://doi.org/10.2210/pdb9s04/pdb) | [10.1016/j.bioorg.2025.109024](https://doi.org/10.1016/j.bioorg.2025.109024) |
| [9S1D](https://www.rcsb.org/structure/9S1D) | [10.2210/pdb9s1d/pdb](https://doi.org/10.2210/pdb9s1d/pdb) | [10.1038/s41467-026-75575-8](https://doi.org/10.1038/s41467-026-75575-8) |
| [9SDS](https://www.rcsb.org/structure/9SDS) | [10.2210/pdb9sds/pdb](https://doi.org/10.2210/pdb9sds/pdb) | [10.1016/j.ijbiomac.2025.148038](https://doi.org/10.1016/j.ijbiomac.2025.148038) |
| [9SKO](https://www.rcsb.org/structure/9SKO) | [10.2210/pdb9sko/pdb](https://doi.org/10.2210/pdb9sko/pdb) | [10.1101/2025.11.17.688817](https://doi.org/10.1101/2025.11.17.688817) |
| [9SKP](https://www.rcsb.org/structure/9SKP) | [10.2210/pdb9skp/pdb](https://doi.org/10.2210/pdb9skp/pdb) | [10.1101/2025.11.17.688817](https://doi.org/10.1101/2025.11.17.688817) |
| [9SNU](https://www.rcsb.org/structure/9SNU) | [10.2210/pdb9snu/pdb](https://doi.org/10.2210/pdb9snu/pdb) | [10.1042/BCJ20260159](https://doi.org/10.1042/BCJ20260159) |
| [9SNW](https://www.rcsb.org/structure/9SNW) | [10.2210/pdb9snw/pdb](https://doi.org/10.2210/pdb9snw/pdb) |  |
| [9SNX](https://www.rcsb.org/structure/9SNX) | [10.2210/pdb9snx/pdb](https://doi.org/10.2210/pdb9snx/pdb) |  |
| [9SNY](https://www.rcsb.org/structure/9SNY) | [10.2210/pdb9sny/pdb](https://doi.org/10.2210/pdb9sny/pdb) |  |
| [9SNZ](https://www.rcsb.org/structure/9SNZ) | [10.2210/pdb9snz/pdb](https://doi.org/10.2210/pdb9snz/pdb) |  |
| [9SO0](https://www.rcsb.org/structure/9SO0) | [10.2210/pdb9so0/pdb](https://doi.org/10.2210/pdb9so0/pdb) |  |
| [9SO1](https://www.rcsb.org/structure/9SO1) | [10.2210/pdb9so1/pdb](https://doi.org/10.2210/pdb9so1/pdb) |  |
| [9SO2](https://www.rcsb.org/structure/9SO2) | [10.2210/pdb9so2/pdb](https://doi.org/10.2210/pdb9so2/pdb) |  |
| [9SO6](https://www.rcsb.org/structure/9SO6) | [10.2210/pdb9so6/pdb](https://doi.org/10.2210/pdb9so6/pdb) |  |
| [9SO8](https://www.rcsb.org/structure/9SO8) | [10.2210/pdb9so8/pdb](https://doi.org/10.2210/pdb9so8/pdb) |  |
| [9SXE](https://www.rcsb.org/structure/9SXE) | [10.2210/pdb9sxe/pdb](https://doi.org/10.2210/pdb9sxe/pdb) |  |
| [9SXF](https://www.rcsb.org/structure/9SXF) | [10.2210/pdb9sxf/pdb](https://doi.org/10.2210/pdb9sxf/pdb) |  |
| [9SXG](https://www.rcsb.org/structure/9SXG) | [10.2210/pdb9sxg/pdb](https://doi.org/10.2210/pdb9sxg/pdb) |  |
| [9T15](https://www.rcsb.org/structure/9T15) | [10.2210/pdb9t15/pdb](https://doi.org/10.2210/pdb9t15/pdb) |  |
| [9T16](https://www.rcsb.org/structure/9T16) | [10.2210/pdb9t16/pdb](https://doi.org/10.2210/pdb9t16/pdb) |  |
| [9T62](https://www.rcsb.org/structure/9T62) | [10.2210/pdb9t62/pdb](https://doi.org/10.2210/pdb9t62/pdb) | [10.1039/d5qi02495a](https://doi.org/10.1039/d5qi02495a) |
| [9T6R](https://www.rcsb.org/structure/9T6R) | [10.2210/pdb9t6r/pdb](https://doi.org/10.2210/pdb9t6r/pdb) |  |
| [9TDQ](https://www.rcsb.org/structure/9TDQ) | [10.2210/pdb9tdq/pdb](https://doi.org/10.2210/pdb9tdq/pdb) | [10.1016/j.ejmech.2026.119182](https://doi.org/10.1016/j.ejmech.2026.119182) |
| [9THY](https://www.rcsb.org/structure/9THY) | [10.2210/pdb9thy/pdb](https://doi.org/10.2210/pdb9thy/pdb) | [10.1007/s00726-026-03525-1](https://doi.org/10.1007/s00726-026-03525-1) |
| [9TM3](https://www.rcsb.org/structure/9TM3) | [10.2210/pdb9tm3/pdb](https://doi.org/10.2210/pdb9tm3/pdb) | [10.1002/ardp.70312](https://doi.org/10.1002/ardp.70312) |
| [9UKQ](https://www.rcsb.org/structure/9UKQ) | [10.2210/pdb9ukq/pdb](https://doi.org/10.2210/pdb9ukq/pdb) | [10.1073/pnas.2518513123](https://doi.org/10.1073/pnas.2518513123) |
| [9UKR](https://www.rcsb.org/structure/9UKR) | [10.2210/pdb9ukr/pdb](https://doi.org/10.2210/pdb9ukr/pdb) | [10.1073/pnas.2518513123](https://doi.org/10.1073/pnas.2518513123) |
| [9UOA](https://www.rcsb.org/structure/9UOA) | [10.2210/pdb9uoa/pdb](https://doi.org/10.2210/pdb9uoa/pdb) | [10.1021/acs.biochem.5c00266](https://doi.org/10.1021/acs.biochem.5c00266) |
| [9US6](https://www.rcsb.org/structure/9US6) | [10.2210/pdb9us6/pdb](https://doi.org/10.2210/pdb9us6/pdb) | [10.1093/jb/mvaf034](https://doi.org/10.1093/jb/mvaf034) |
| [9UYY](https://www.rcsb.org/structure/9UYY) | [10.2210/pdb9uyy/pdb](https://doi.org/10.2210/pdb9uyy/pdb) | [10.1111/febs.70476](https://doi.org/10.1111/febs.70476) |
| [9UYZ](https://www.rcsb.org/structure/9UYZ) | [10.2210/pdb9uyz/pdb](https://doi.org/10.2210/pdb9uyz/pdb) | [10.1111/febs.70476](https://doi.org/10.1111/febs.70476) |
| [9UZ0](https://www.rcsb.org/structure/9UZ0) | [10.2210/pdb9uz0/pdb](https://doi.org/10.2210/pdb9uz0/pdb) | [10.1111/febs.70476](https://doi.org/10.1111/febs.70476) |
| [9UZ1](https://www.rcsb.org/structure/9UZ1) | [10.2210/pdb9uz1/pdb](https://doi.org/10.2210/pdb9uz1/pdb) | [10.1111/febs.70476](https://doi.org/10.1111/febs.70476) |
| [9UZ2](https://www.rcsb.org/structure/9UZ2) | [10.2210/pdb9uz2/pdb](https://doi.org/10.2210/pdb9uz2/pdb) | [10.1111/febs.70476](https://doi.org/10.1111/febs.70476) |
| [9UZ3](https://www.rcsb.org/structure/9UZ3) | [10.2210/pdb9uz3/pdb](https://doi.org/10.2210/pdb9uz3/pdb) | [10.1111/febs.70476](https://doi.org/10.1111/febs.70476) |
| [9UZ4](https://www.rcsb.org/structure/9UZ4) | [10.2210/pdb9uz4/pdb](https://doi.org/10.2210/pdb9uz4/pdb) | [10.1111/febs.70476](https://doi.org/10.1111/febs.70476) |
| [9UZ5](https://www.rcsb.org/structure/9UZ5) | [10.2210/pdb9uz5/pdb](https://doi.org/10.2210/pdb9uz5/pdb) | [10.1111/febs.70476](https://doi.org/10.1111/febs.70476) |
| [9V17](https://www.rcsb.org/structure/9V17) | [10.2210/pdb9v17/pdb](https://doi.org/10.2210/pdb9v17/pdb) | [10.1073/pnas.2518513123](https://doi.org/10.1073/pnas.2518513123) |
| [9VAK](https://www.rcsb.org/structure/9VAK) | [10.2210/pdb9vak/pdb](https://doi.org/10.2210/pdb9vak/pdb) | [10.1002/1873-3468.70217](https://doi.org/10.1002/1873-3468.70217) |
| [9VZR](https://www.rcsb.org/structure/9VZR) | [10.2210/pdb9vzr/pdb](https://doi.org/10.2210/pdb9vzr/pdb) | [10.1002/cssc.202502560](https://doi.org/10.1002/cssc.202502560) |
| [9WFH](https://www.rcsb.org/structure/9WFH) | [10.2210/pdb9wfh/pdb](https://doi.org/10.2210/pdb9wfh/pdb) | [10.1002/1873-3468.70217](https://doi.org/10.1002/1873-3468.70217) |
| [9WFI](https://www.rcsb.org/structure/9WFI) | [10.2210/pdb9wfi/pdb](https://doi.org/10.2210/pdb9wfi/pdb) | [10.1016/j.ijbiomac.2026.154065](https://doi.org/10.1016/j.ijbiomac.2026.154065) |
| [9WVU](https://www.rcsb.org/structure/9WVU) | [10.2210/pdb9wvu/pdb](https://doi.org/10.2210/pdb9wvu/pdb) |  |
| [9WXE](https://www.rcsb.org/structure/9WXE) | [10.2210/pdb9wxe/pdb](https://doi.org/10.2210/pdb9wxe/pdb) | [10.1093/bulcsj/uoag023](https://doi.org/10.1093/bulcsj/uoag023) |
| [9XYK](https://www.rcsb.org/structure/9XYK) | [10.2210/pdb9xyk/pdb](https://doi.org/10.2210/pdb9xyk/pdb) | [10.1021/acs.jmedchem.5c02680](https://doi.org/10.1021/acs.jmedchem.5c02680) |
| [9XYL](https://www.rcsb.org/structure/9XYL) | [10.2210/pdb9xyl/pdb](https://doi.org/10.2210/pdb9xyl/pdb) | [10.1021/acs.jmedchem.5c02680](https://doi.org/10.1021/acs.jmedchem.5c02680) |
| [9XZZ](https://www.rcsb.org/structure/9XZZ) | [10.2210/pdb9xzz/pdb](https://doi.org/10.2210/pdb9xzz/pdb) | [10.1021/acs.jmedchem.5c02680](https://doi.org/10.1021/acs.jmedchem.5c02680) |
| [9Y4R](https://www.rcsb.org/structure/9Y4R) | [10.2210/pdb9y4r/pdb](https://doi.org/10.2210/pdb9y4r/pdb) |  |
| [9Y4S](https://www.rcsb.org/structure/9Y4S) | [10.2210/pdb9y4s/pdb](https://doi.org/10.2210/pdb9y4s/pdb) |  |
| [9Y4U](https://www.rcsb.org/structure/9Y4U) | [10.2210/pdb9y4u/pdb](https://doi.org/10.2210/pdb9y4u/pdb) |  |
| [9Y81](https://www.rcsb.org/structure/9Y81) | [10.2210/pdb9y81/pdb](https://doi.org/10.2210/pdb9y81/pdb) | [10.1002/pro.70884](https://doi.org/10.1002/pro.70884) |
| [9Y83](https://www.rcsb.org/structure/9Y83) | [10.2210/pdb9y83/pdb](https://doi.org/10.2210/pdb9y83/pdb) |  |
| [9Y8H](https://www.rcsb.org/structure/9Y8H) | [10.2210/pdb9y8h/pdb](https://doi.org/10.2210/pdb9y8h/pdb) |  |
| [9Y9Y](https://www.rcsb.org/structure/9Y9Y) | [10.2210/pdb9y9y/pdb](https://doi.org/10.2210/pdb9y9y/pdb) |  |
| [9YAA](https://www.rcsb.org/structure/9YAA) | [10.2210/pdb9yaa/pdb](https://doi.org/10.2210/pdb9yaa/pdb) |  |
| [9YFB](https://www.rcsb.org/structure/9YFB) | [10.2210/pdb9yfb/pdb](https://doi.org/10.2210/pdb9yfb/pdb) |  |
| [9YFI](https://www.rcsb.org/structure/9YFI) | [10.2210/pdb9yfi/pdb](https://doi.org/10.2210/pdb9yfi/pdb) |  |
| [9YFK](https://www.rcsb.org/structure/9YFK) | [10.2210/pdb9yfk/pdb](https://doi.org/10.2210/pdb9yfk/pdb) |  |
| [9YGK](https://www.rcsb.org/structure/9YGK) | [10.2210/pdb9ygk/pdb](https://doi.org/10.2210/pdb9ygk/pdb) |  |
| [9YH9](https://www.rcsb.org/structure/9YH9) | [10.2210/pdb9yh9/pdb](https://doi.org/10.2210/pdb9yh9/pdb) |  |
| [9YIS](https://www.rcsb.org/structure/9YIS) | [10.2210/pdb9yis/pdb](https://doi.org/10.2210/pdb9yis/pdb) |  |
| [9YIT](https://www.rcsb.org/structure/9YIT) | [10.2210/pdb9yit/pdb](https://doi.org/10.2210/pdb9yit/pdb) |  |
| [9YL5](https://www.rcsb.org/structure/9YL5) | [10.2210/pdb9yl5/pdb](https://doi.org/10.2210/pdb9yl5/pdb) |  |
| [9YMM](https://www.rcsb.org/structure/9YMM) | [10.2210/pdb9ymm/pdb](https://doi.org/10.2210/pdb9ymm/pdb) |  |
| [9YN9](https://www.rcsb.org/structure/9YN9) | [10.2210/pdb9yn9/pdb](https://doi.org/10.2210/pdb9yn9/pdb) |  |
| [9YON](https://www.rcsb.org/structure/9YON) | [10.2210/pdb9yon/pdb](https://doi.org/10.2210/pdb9yon/pdb) |  |
| [9YRU](https://www.rcsb.org/structure/9YRU) | [10.2210/pdb9yru/pdb](https://doi.org/10.2210/pdb9yru/pdb) |  |
| [9YRW](https://www.rcsb.org/structure/9YRW) | [10.2210/pdb9yrw/pdb](https://doi.org/10.2210/pdb9yrw/pdb) |  |
| [9YRX](https://www.rcsb.org/structure/9YRX) | [10.2210/pdb9yrx/pdb](https://doi.org/10.2210/pdb9yrx/pdb) |  |
| [9YRZ](https://www.rcsb.org/structure/9YRZ) | [10.2210/pdb9yrz/pdb](https://doi.org/10.2210/pdb9yrz/pdb) |  |
| [9YS0](https://www.rcsb.org/structure/9YS0) | [10.2210/pdb9ys0/pdb](https://doi.org/10.2210/pdb9ys0/pdb) |  |
| [9YS1](https://www.rcsb.org/structure/9YS1) | [10.2210/pdb9ys1/pdb](https://doi.org/10.2210/pdb9ys1/pdb) |  |
| [9YS2](https://www.rcsb.org/structure/9YS2) | [10.2210/pdb9ys2/pdb](https://doi.org/10.2210/pdb9ys2/pdb) |  |
| [9YT0](https://www.rcsb.org/structure/9YT0) | [10.2210/pdb9yt0/pdb](https://doi.org/10.2210/pdb9yt0/pdb) |  |
| [9YT2](https://www.rcsb.org/structure/9YT2) | [10.2210/pdb9yt2/pdb](https://doi.org/10.2210/pdb9yt2/pdb) |  |
| [9YT3](https://www.rcsb.org/structure/9YT3) | [10.2210/pdb9yt3/pdb](https://doi.org/10.2210/pdb9yt3/pdb) |  |
| [9YT5](https://www.rcsb.org/structure/9YT5) | [10.2210/pdb9yt5/pdb](https://doi.org/10.2210/pdb9yt5/pdb) |  |
| [9YWI](https://www.rcsb.org/structure/9YWI) | [10.2210/pdb9ywi/pdb](https://doi.org/10.2210/pdb9ywi/pdb) |  |
| [9YZA](https://www.rcsb.org/structure/9YZA) | [10.2210/pdb9yza/pdb](https://doi.org/10.2210/pdb9yza/pdb) |  |
| [9YZF](https://www.rcsb.org/structure/9YZF) | [10.2210/pdb9yzf/pdb](https://doi.org/10.2210/pdb9yzf/pdb) |  |
| [9YZG](https://www.rcsb.org/structure/9YZG) | [10.2210/pdb9yzg/pdb](https://doi.org/10.2210/pdb9yzg/pdb) |  |
| [9YZI](https://www.rcsb.org/structure/9YZI) | [10.2210/pdb9yzi/pdb](https://doi.org/10.2210/pdb9yzi/pdb) |  |
| [9YZJ](https://www.rcsb.org/structure/9YZJ) | [10.2210/pdb9yzj/pdb](https://doi.org/10.2210/pdb9yzj/pdb) |  |
| [9YZL](https://www.rcsb.org/structure/9YZL) | [10.2210/pdb9yzl/pdb](https://doi.org/10.2210/pdb9yzl/pdb) |  |
| [9YZM](https://www.rcsb.org/structure/9YZM) | [10.2210/pdb9yzm/pdb](https://doi.org/10.2210/pdb9yzm/pdb) |  |
| [9YZO](https://www.rcsb.org/structure/9YZO) | [10.2210/pdb9yzo/pdb](https://doi.org/10.2210/pdb9yzo/pdb) |  |
| [9YZP](https://www.rcsb.org/structure/9YZP) | [10.2210/pdb9yzp/pdb](https://doi.org/10.2210/pdb9yzp/pdb) |  |
| [9YZQ](https://www.rcsb.org/structure/9YZQ) | [10.2210/pdb9yzq/pdb](https://doi.org/10.2210/pdb9yzq/pdb) |  |
| [9YZS](https://www.rcsb.org/structure/9YZS) | [10.2210/pdb9yzs/pdb](https://doi.org/10.2210/pdb9yzs/pdb) |  |
| [9YZT](https://www.rcsb.org/structure/9YZT) | [10.2210/pdb9yzt/pdb](https://doi.org/10.2210/pdb9yzt/pdb) |  |
| [9YZU](https://www.rcsb.org/structure/9YZU) | [10.2210/pdb9yzu/pdb](https://doi.org/10.2210/pdb9yzu/pdb) |  |
| [9Z1A](https://www.rcsb.org/structure/9Z1A) | [10.2210/pdb9z1a/pdb](https://doi.org/10.2210/pdb9z1a/pdb) |  |
| [9Z1B](https://www.rcsb.org/structure/9Z1B) | [10.2210/pdb9z1b/pdb](https://doi.org/10.2210/pdb9z1b/pdb) |  |
| [9Z1C](https://www.rcsb.org/structure/9Z1C) | [10.2210/pdb9z1c/pdb](https://doi.org/10.2210/pdb9z1c/pdb) |  |
| [9Z1D](https://www.rcsb.org/structure/9Z1D) | [10.2210/pdb9z1d/pdb](https://doi.org/10.2210/pdb9z1d/pdb) |  |
| [9Z2X](https://www.rcsb.org/structure/9Z2X) | [10.2210/pdb9z2x/pdb](https://doi.org/10.2210/pdb9z2x/pdb) | [10.1002/pro.70884](https://doi.org/10.1002/pro.70884) |
| [9Z2Y](https://www.rcsb.org/structure/9Z2Y) | [10.2210/pdb9z2y/pdb](https://doi.org/10.2210/pdb9z2y/pdb) |  |
| [9Z2Z](https://www.rcsb.org/structure/9Z2Z) | [10.2210/pdb9z2z/pdb](https://doi.org/10.2210/pdb9z2z/pdb) | [10.1002/pro.70884](https://doi.org/10.1002/pro.70884) |
| [9Z4D](https://www.rcsb.org/structure/9Z4D) | [10.2210/pdb9z4d/pdb](https://doi.org/10.2210/pdb9z4d/pdb) |  |
| [9Z4E](https://www.rcsb.org/structure/9Z4E) | [10.2210/pdb9z4e/pdb](https://doi.org/10.2210/pdb9z4e/pdb) |  |
| [9Z55](https://www.rcsb.org/structure/9Z55) | [10.2210/pdb9z55/pdb](https://doi.org/10.2210/pdb9z55/pdb) |  |
| [9Z6R](https://www.rcsb.org/structure/9Z6R) | [10.2210/pdb9z6r/pdb](https://doi.org/10.2210/pdb9z6r/pdb) |  |
| [9Z71](https://www.rcsb.org/structure/9Z71) | [10.2210/pdb9z71/pdb](https://doi.org/10.2210/pdb9z71/pdb) | [10.1038/s44318-026-00831-y](https://doi.org/10.1038/s44318-026-00831-y) |
| [9Z73](https://www.rcsb.org/structure/9Z73) | [10.2210/pdb9z73/pdb](https://doi.org/10.2210/pdb9z73/pdb) | [10.1038/s44318-026-00831-y](https://doi.org/10.1038/s44318-026-00831-y) |
| [9Z7O](https://www.rcsb.org/structure/9Z7O) | [10.2210/pdb9z7o/pdb](https://doi.org/10.2210/pdb9z7o/pdb) | [10.1038/s44318-026-00831-y](https://doi.org/10.1038/s44318-026-00831-y) |
| [9Z8K](https://www.rcsb.org/structure/9Z8K) | [10.2210/pdb9z8k/pdb](https://doi.org/10.2210/pdb9z8k/pdb) |  |
| [9Z9C](https://www.rcsb.org/structure/9Z9C) | [10.2210/pdb9z9c/pdb](https://doi.org/10.2210/pdb9z9c/pdb) |  |
| [9ZAG](https://www.rcsb.org/structure/9ZAG) | [10.2210/pdb9zag/pdb](https://doi.org/10.2210/pdb9zag/pdb) |  |
| [9ZAO](https://www.rcsb.org/structure/9ZAO) | [10.2210/pdb9zao/pdb](https://doi.org/10.2210/pdb9zao/pdb) |  |
| [9ZAV](https://www.rcsb.org/structure/9ZAV) | [10.2210/pdb9zav/pdb](https://doi.org/10.2210/pdb9zav/pdb) |  |
| [9ZAX](https://www.rcsb.org/structure/9ZAX) | [10.2210/pdb9zax/pdb](https://doi.org/10.2210/pdb9zax/pdb) |  |
| [9ZK0](https://www.rcsb.org/structure/9ZK0) | [10.2210/pdb9zk0/pdb](https://doi.org/10.2210/pdb9zk0/pdb) |  |
| [9ZK1](https://www.rcsb.org/structure/9ZK1) | [10.2210/pdb9zk1/pdb](https://doi.org/10.2210/pdb9zk1/pdb) |  |
| [9ZK2](https://www.rcsb.org/structure/9ZK2) | [10.2210/pdb9zk2/pdb](https://doi.org/10.2210/pdb9zk2/pdb) |  |
| [9ZK3](https://www.rcsb.org/structure/9ZK3) | [10.2210/pdb9zk3/pdb](https://doi.org/10.2210/pdb9zk3/pdb) |  |
| [9ZK4](https://www.rcsb.org/structure/9ZK4) | [10.2210/pdb9zk4/pdb](https://doi.org/10.2210/pdb9zk4/pdb) |  |
| [9ZK5](https://www.rcsb.org/structure/9ZK5) | [10.2210/pdb9zk5/pdb](https://doi.org/10.2210/pdb9zk5/pdb) |  |
| [9ZK6](https://www.rcsb.org/structure/9ZK6) | [10.2210/pdb9zk6/pdb](https://doi.org/10.2210/pdb9zk6/pdb) |  |
| [9ZM4](https://www.rcsb.org/structure/9ZM4) | [10.2210/pdb9zm4/pdb](https://doi.org/10.2210/pdb9zm4/pdb) |  |
| [9ZMV](https://www.rcsb.org/structure/9ZMV) | [10.2210/pdb9zmv/pdb](https://doi.org/10.2210/pdb9zmv/pdb) |  |
| [9ZMW](https://www.rcsb.org/structure/9ZMW) | [10.2210/pdb9zmw/pdb](https://doi.org/10.2210/pdb9zmw/pdb) |  |
| [9ZMX](https://www.rcsb.org/structure/9ZMX) | [10.2210/pdb9zmx/pdb](https://doi.org/10.2210/pdb9zmx/pdb) |  |
| [9ZNH](https://www.rcsb.org/structure/9ZNH) | [10.2210/pdb9znh/pdb](https://doi.org/10.2210/pdb9znh/pdb) |  |
| [9ZNJ](https://www.rcsb.org/structure/9ZNJ) | [10.2210/pdb9znj/pdb](https://doi.org/10.2210/pdb9znj/pdb) |  |
| [9ZOG](https://www.rcsb.org/structure/9ZOG) | [10.2210/pdb9zog/pdb](https://doi.org/10.2210/pdb9zog/pdb) |  |
| [9ZOI](https://www.rcsb.org/structure/9ZOI) | [10.2210/pdb9zoi/pdb](https://doi.org/10.2210/pdb9zoi/pdb) |  |
| [9ZPB](https://www.rcsb.org/structure/9ZPB) | [10.2210/pdb9zpb/pdb](https://doi.org/10.2210/pdb9zpb/pdb) |  |
| [9ZPG](https://www.rcsb.org/structure/9ZPG) | [10.2210/pdb9zpg/pdb](https://doi.org/10.2210/pdb9zpg/pdb) | [10.1002/pro.70884](https://doi.org/10.1002/pro.70884) |
| [9ZPU](https://www.rcsb.org/structure/9ZPU) | [10.2210/pdb9zpu/pdb](https://doi.org/10.2210/pdb9zpu/pdb) |  |
