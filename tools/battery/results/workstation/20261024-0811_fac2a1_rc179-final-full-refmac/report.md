# Rugnux battery - 20261024-0811_fac2a1_rc179-final-full-refmac

- rugnux 1.0.0-rc.179, sha256 6ba34548b763bbad, build flags: Release CXX_FLAGS='-march=x86-64-v3' CUDA=ON
- runner fac2a1742, host mpc2898.psi.ch, 2026-10-24T08:11:19 -> 2026-10-24T10:34:32
- hardware: AMD Ryzen 9 5950X 16-Core Processor, 3.40 GHz nominal (acpi_cppc), 5.08 GHz max boost, 16C/32T, 1 socket(s), 125 GiB RAM, GPU: NVIDIA GeForce RTX 5080 (16303 MiB)
- arms: open, inhouse; 255 sets (full arm)
- timing: GPU was not shared during the run
- command options: (none beyond output selection)
- command, open arm: `rugnux --model <deposited coordinates> <input>` (without --model where there is no deposited model: small molecules, unpublished sets)
- command, inhouse arm: `rugnux --report-resolution <XDS d_min>,<XDS d_max> [--model <reference model>] <input>`: the second statistics table at XDS's range is report-only; where XDS kept Friedel mates apart the scorer reads the run's own per-hand table, which needs no flag. --model where the set names a PDB entry of its crystal form (the standard proteins)
- REFMAC check: REFMAC 5.8.0431, CCP4 9.0.014

## Summary

| arm | sets | pass | of which alt | fail | crash | unscored | not run | pass rate | median res. gain | median ISa | median R_meas | median time s | total time min |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| open | 207 | 197 | 5 | 5 | 0 | 5 | 0 | 197/202 (98%) | +12.0% | 13.5 | 14.2% | 16 | 64.5 |
| inhouse | 48 | 48 | 0 | 0 | 0 | 0 | 0 | 48/48 (100%) | +6.2% | 22.7 | 11.0% | 10 | 8.4 |

_Plot in report.html: verdicts per arm_

Pass rate is over the scored sets (pass + fail + crash). `of which alt` counts the passes that are already in `pass`: rows where the answer matched an accepted alternative reference rather than the deposition, listed under Accepted alternatives below. In the bar chart they are drawn as their own segment. Every number in this table is rugnux's own run at its own resolution cut: what a user gets. Resolution gain is (reference d_min - our d_min) / reference d_min: positive = finer than the deposition, or than XDS. Medians leave out the no-crystal controls. R_meas and CC1/2 are pooled over each run's own resolution range, so they describe a run and do not rank two; the like-for-like comparison with XDS is the reference-range table below. Each set runs once, so every time includes reading its images from disk (unless they were still in the page cache from before the run).

### By population

| arm | population | sets | pass rate | median res. gain |
|:--|:--|--:|:--|--:|
| open | SMV | 2 | 2/2 (100%) | +11.3% |
| open | cbf | 99 | 95/96 (99%) | +11.7% |
| open | cdte | 3 | 3/3 (100%) | +5.3% |
| open | cubic | 13 | 13/13 (100%) | +15.5% |
| open | diffuse | 4 | 4/4 (100%) | +9.9% |
| open | h5 | 58 | 58/58 (100%) | +12.6% |
| open | hexagonal | 19 | 18/18 (100%) | +13.4% |
| open | home-source | 11 | 9/10 (90%) | +13.2% |
| open | large-cell | 5 | 5/5 (100%) | +9.5% |
| open | long-axis | 6 | 6/6 (100%) | +14.8% |
| open | long-wavelength | 2 | 2/2 (100%) | +8.2% |
| open | low-resolution | 1 | 1/1 (100%) | -8.3% |
| open | marCCD | 17 | 16/17 (94%) | +11.9% |
| open | marccd | 8 | 7/7 (100%) | +11.7% |
| open | monoclinic | 49 | 45/49 (92%) | +12.4% |
| open | nxs | 2 | 1/1 (100%) | +7.1% |
| open | orthorhombic | 49 | 47/48 (98%) | +11.5% |
| open | pseudo-merohedral | 4 | 2/4 (50%) | +10.9% |
| open | pseudo-symmetry | 7 | 7/7 (100%) | +8.2% |
| open | small-molecule | 6 | 5/5 (100%) | -12.9% |
| open | smv | 21 | 18/21 (86%) | +11.7% |
| open | tetragonal | 25 | 25/25 (100%) | +10.3% |
| open | tncs | 5 | 4/5 (80%) | +12.6% |
| open | triclinic | 13 | 13/13 (100%) | +8.6% |
| open | trigonal | 19 | 18/18 (100%) | +13.6% |
| open | twin | 14 | 10/13 (77%) | +10.4% |
| open | two-wavelength | 2 | 2/2 (100%) | +10.8% |
| open | virus | 1 | 1/1 (100%) | +9.5% |
| inhouse | control | 2 | 2/2 (100%) | - |
| inhouse | cubic | 1 | 1/1 (100%) | +2.4% |
| inhouse | cytochrome-c | 4 | 4/4 (100%) | +11.1% |
| inhouse | h5 | 48 | 48/48 (100%) | +6.2% |
| inhouse | hexagonal | 2 | 2/2 (100%) | - |
| inhouse | insulin | 9 | 9/9 (100%) | +4.9% |
| inhouse | iodine | 2 | 2/2 (100%) | +16.3% |
| inhouse | long-wavelength | 7 | 7/7 (100%) | +0.9% |
| inhouse | lysozyme | 12 | 12/12 (100%) | +7.0% |
| inhouse | monoclinic | 3 | 3/3 (100%) | +2.6% |
| inhouse | myoglobin | 6 | 6/6 (100%) | -2.0% |
| inhouse | orthorhombic | 1 | 1/1 (100%) | +2.8% |
| inhouse | pink-beam | 3 | 3/3 (100%) | +15.6% |
| inhouse | small-molecule | 8 | 8/8 (100%) | +2.7% |
| inhouse | tetragonal | 1 | 1/1 (100%) | +10.3% |
| inhouse | thaumatin | 7 | 7/7 (100%) | +2.7% |
| inhouse | twin | 4 | 4/4 (100%) | -16.6% |

### Distributions (sets that merged, controls left out)

| arm | metric | n | min | q1 | median | q3 | max |
|:--|:--|--:|--:|--:|--:|--:|--:|
| open | ISa | 207 | 3.9 | 9.9 | 13.5 | 19.3 | 57.9 |
| open | R_meas | 207 | 2.3% | 9.1% | 14.2% | 22.2% | 365.4% |
| open | CC1/2 | 207 | 0.927 | 0.995 | 0.998 | 0.999 | 1.000 |
| open | res. gain % | 203 | -68.3 | +7.9 | +12.0 | +16.6 | +34.3 |
| open | low-res shell R_meas | 207 | 1.4% | 4.1% | 5.5% | 8.1% | 34.6% |
| open | R_model, shell-scaled | 201 | 0.098 | 0.179 | 0.209 | 0.247 | 0.580 |
| open | R_free (placement, within-run only) | 201 | 0.121 | 0.189 | 0.218 | 0.256 | 0.573 |
| open | radial misfit | 201 | 0.02 | 0.09 | 0.12 | 0.16 | 0.36 |
| open | R_free ratio | 201 | 0.804 | 0.958 | 1.025 | 1.105 | 3.390 |
| open | anomalous map at the scatterers, sigma | 201 | -3.32 | 0.69 | 1.42 | 3.46 | 29.15 |
| open | REFMAC R_free ratio | 201 | 0.807 | 0.982 | 1.001 | 1.026 | 1.381 |
| open | dCC vs depositor, all | 201 | -0.367 | -0.019 | -0.004 | +0.003 | +0.196 |
| open | dCC vs depositor, outer 2 shells | 201 | -0.599 | -0.030 | -0.001 | +0.031 | +0.323 |
| open | CC(Fc^2) past the deposited limit | 189 | -0.088 | 0.225 | 0.296 | 0.374 | 0.925 |
| open | time s | 207 | 2 | 10 | 16 | 23 | 82 |
| inhouse | ISa | 45 | 2.6 | 10.9 | 22.7 | 32.7 | 52.1 |
| inhouse | R_meas | 46 | 2.7% | 6.4% | 11.0% | 20.8% | 107.5% |
| inhouse | CC1/2 | 46 | 0.583 | 0.998 | 0.999 | 1.000 | 1.000 |
| inhouse | res. gain % | 44 | -55.2 | +2.0 | +6.2 | +11.6 | +21.5 |
| inhouse | ref-range ISa / XDS | 44 | 0.208 | 0.875 | 1.098 | 1.298 | 6.933 |
| inhouse | ref-range R_meas / XDS | 44 | 0.220 | 0.838 | 0.926 | 1.019 | 1.812 |
| inhouse | low-res shell R_meas | 46 | 2.2% | 3.9% | 4.8% | 7.9% | 44.7% |
| inhouse | ref-range low-res R_meas / XDS | 44 | 0.239 | 0.850 | 1.027 | 1.145 | 2.659 |
| inhouse | ref-range CC1/2 noise / XDS | 44 | 0.04 | 0.32 | 0.52 | 0.80 | 42.58 |
| inhouse | R_model, shell-scaled | 38 | 0.183 | 0.228 | 0.258 | 0.289 | 0.500 |
| inhouse | R_free (placement, within-run only) | 38 | 0.175 | 0.237 | 0.289 | 0.336 | 0.524 |
| inhouse | radial misfit | 38 | 0.03 | 0.07 | 0.11 | 0.17 | 0.31 |
| inhouse | R_free ratio | 38 | 0.938 | 1.195 | 1.536 | 1.784 | 2.404 |
| inhouse | anomalous map at the scatterers, sigma | 38 | 0.12 | 1.48 | 3.28 | 6.05 | 11.78 |
| inhouse | time s | 46 | 4 | 7 | 9 | 13 | 28 |

### Per set, against the reference

_Plot in report.html: open: d_min(rugnux, own cut) / d_min(reference), one point per set, sorted; below 1 = finer than the reference_

_Plot in report.html: inhouse: d_min(rugnux, own cut) / d_min(reference), one point per set, sorted; below 1 = finer than the reference_

_Plot in report.html: inhouse: ISa of the reference-range table (the error model refitted on it) / XDS's ISa; above 1 = rugnux's error model is the better one. One point per set, sorted._

_Plot in report.html: inhouse: R_meas over the reference range / XDS's R_meas; below 1 = rugnux's merge is the more consistent one. One point per set, sorted._

_Plot in report.html: inhouse: R_meas of the lowest-resolution shell of the reference-range table / of XDS's table; below 1 = rugnux's strong reflections agree better. One point per set, sorted._

_Plot in report.html: inhouse: half-set noise over the reference range read off CC1/2 (1 / CC1/2 - 1) / XDS's; 2 = as noisy as XDS's merge would be with half its observations (not scored). One point per set, sorted._

_Plot in report.html: R_free of the deposited model against our merge, as rugnux reports it with --model (a rigid-body placement, scored on rugnux's own free set: a trend number, not a refinement) / the R_free the depositor published, one point per set, sorted; below 1 = lower than published_

_Plot in report.html: REFMAC check (--model-check): R_free of the deposited model against our merge / against the deposited structure factors, both on the depositor's free set with the same protocol, one point per set, sorted; below 1 = our data fit the model better_

Read with the manifest's note: 3mc4 - reference mismatch: the frames are a crystal twinned ~30% (law k,h,-l, confirmed with XDS on the same frames); the deposited data are an untwinned crystal of the same form; 3r6o - reference mismatch: the frames are a crystal twinned ~30% (law k,h,-l, confirmed with XDS on the same frames); the deposited data are an untwinned crystal of the same form

### Against the depositor's data

Per resolution shell, the rank correlation of our merged intensities with |Fc|^2 minus that of the depositor's own data, on the reflections both carry (d < 4 A, eight shells of equal count), |Fc| from the deposited model as it is (no bulk solvent, no refinement; depdata_check.py). The model was refined against the depositor's data, so zero is already a good result: across a corpus the median sits near -0.01. 'Past the limit' is CC(I, |Fc|^2) of our reflections in the outermost of up to three shells beyond the deposited data's limit, which the model never saw: clearly above zero there is signal. Reported, never scored.

| set | dep. data | our d_min | dep. d_min | common refl. | dCC all | dCC outer 2 | CC past limit | to d A | REFMAC ratio | ISa | tags |
|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|:--|
| 3r6o | F | 1.67 | 1.95 | 19850 | -0.262 | -0.599 | 0.101 | 1.67 | 1.165 | 8.4 | smv, tetragonal, home-source |
| 2wnq | F | 1.65 | 1.80 | 101895 | -0.145 | -0.550 | 0.078 | 1.65 | 1.057 | 10.6 | smv, monoclinic, twin, pseudo-merohedral |
| 4bwl | F | 1.68 | 2.00 | 72820 | -0.318 | -0.522 | 0.118 | 1.68 | 1.033 | 13.7 | smv, monoclinic, twin, pseudo-merohedral |
| 2xfw | F | 1.54 | 1.65 | 147572 | -0.107 | -0.451 | 0.300 | 1.54 | 1.143 | 15.3 | smv, monoclinic, twin, pseudo-merohedral |
| 9qw8 | I | 1.69 | 1.80 | 37910 | -0.367 | -0.422 | 0.151 | 1.69 | 1.381 | 5.2 | h5, triclinic |
| 3mc4 | F | 1.73 | 1.95 | 27464 | -0.170 | -0.373 | 0.248 | 1.73 | 1.360 | 11.6 | smv, trigonal, home-source |
| 3p85 | F | 1.62 | 1.90 | 24365 | -0.163 | -0.362 | 0.290 | 1.61 | 0.957 | 8.5 | smv, hexagonal, home-source |
| 2wnn | F | 1.43 | 1.65 | 123464 | -0.056 | -0.348 | 0.211 | 1.43 | 0.807 | 15.2 | smv, monoclinic, twin, pseudo-merohedral |
| 2wnz | F | 1.83 | 1.85 | 96596 | -0.088 | -0.331 | 0.102 | 1.83 | 1.091 | 17.3 | smv, monoclinic, pseudo-symmetry |
| 9qw2 | F | 1.82 | 1.92 | 43869 | -0.180 | -0.325 | 0.387 | 1.82 | 1.213 | 6.4 | cbf, monoclinic, pseudo-symmetry |
| 9lxl | I | 2.08 | 2.19 | 18039 | -0.277 | -0.275 | 0.074 | 2.07 | 1.065 | 6.2 | h5, tetragonal |
| 6yqf | I | 3.15 | 3.33 | 932 | -0.138 | -0.235 | -0.088 | 3.15 | 0.989 | 5.3 | cbf, orthorhombic |
| 9hnc | F | 1.64 | 1.88 | 404682 | -0.061 | -0.234 | 0.377 | 1.63 | 0.976 | 13.6 | cbf, monoclinic |
| 6r72 | F | 4.39 | 3.95 | 19010 | -0.092 | -0.232 | - | - | 1.035 | 16.6 | h5, monoclinic |
| 5ky6 | F | 1.50 | 1.94 | 86694 | -0.129 | -0.211 | 0.167 | 1.50 | 1.105 | 6.9 | marccd |
| 9rcs | I | 3.28 | 3.01 | 2015 | -0.217 | -0.211 | - | - | 1.009 | 7.4 | h5, monoclinic, cdte |
| 3meb | F | 1.63 | 1.90 | 59518 | -0.049 | -0.145 | 0.293 | 1.63 | 1.062 | 12.4 | smv, monoclinic, home-source |
| 7bgu | I | 2.38 | 2.43 | 14717 | -0.034 | -0.136 | 0.057 | 2.38 | 1.026 | 18.6 | marCCD, triclinic |
| 9rci | F | 1.69 | 1.66 | 39457 | -0.033 | -0.129 | - | - | 1.044 | 7.5 | h5, triclinic, tncs |
| 8qq7 | I | 3.21 | 3.62 | 5507 | -0.101 | -0.116 | -0.042 | 3.20 | 1.066 | 6.0 | cbf, hexagonal |
| 8k1g | F | 1.62 | 2.09 | 34025 | -0.079 | -0.109 | 0.275 | 1.62 | 0.970 | 11.6 | cbf, tetragonal |
| 6ze4 | I | 1.29 | 1.60 | 136770 | -0.099 | -0.107 | 0.290 | 1.30 | 1.088 | 10.9 | cbf, orthorhombic |
| 5epe | F | 1.75 | 1.90 | 22792 | -0.029 | -0.103 | 0.345 | 1.75 | 1.052 | 11.1 | marCCD, cubic |
| 6u7g | I | 1.89 | 2.35 | 87246 | -0.055 | -0.102 | 0.234 | 1.89 | 0.974 | 13.5 | h5, monoclinic |
| 6zqr | F | 1.77 | 1.93 | 37169 | -0.047 | -0.099 | 0.296 | 1.76 | 1.058 | 8.9 | smv |
| 9pbb | I | 1.80 | 2.16 | 11259 | -0.036 | -0.093 | 0.173 | 1.80 | 0.972 | 15.9 | cbf, monoclinic |
| 6zqy | F | 1.69 | 1.85 | 47653 | -0.018 | -0.087 | 0.301 | 1.69 | 1.047 | 13.0 | smv |
| 9hs7 | F | 1.66 | 1.70 | 9595 | -0.143 | -0.084 | 0.058 | 1.66 | 0.955 | 11.5 | cbf, hexagonal |
| 8c3e | I | 1.68 | 2.10 | 4064 | -0.032 | -0.079 | 0.077 | 1.68 | 1.012 | 5.7 | cbf, trigonal, home-source, twin |
| 6z9g | F | 1.62 | 1.74 | 166211 | -0.071 | -0.078 | 0.213 | 1.61 | 1.002 | 10.7 | h5, tncs |
| 7arr | I | 0.92 | 1.10 | 47749 | -0.031 | -0.073 | 0.330 | 0.92 | 1.022 | 18.6 | cbf, triclinic |
| 6jgh | I | 0.88 | 0.94 | 139811 | -0.012 | -0.067 | 0.352 | 0.88 | 1.066 | 6.7 | marccd |
| 6qaj | I | 2.78 | 2.63 | 4121 | -0.132 | -0.064 | - | - | 0.954 | 12.8 | cbf |
| 5f6m | I | 1.09 | 1.10 | 68757 | -0.006 | -0.059 | 0.365 | 1.09 | 1.034 | 23.0 | cbf, orthorhombic, diffuse |
| 7tcd | I | 1.67 | 1.70 | 27126 | -0.043 | -0.056 | 0.187 | 1.66 | 0.971 | 18.0 | h5, monoclinic |
| 6z8o | F | 2.16 | 2.20 | 22410 | -0.154 | -0.055 | 0.125 | 2.16 | 1.056 | 14.5 | h5, monoclinic |
| 5t39 | I | 1.00 | 1.10 | 92595 | -0.009 | -0.054 | 0.410 | 1.00 | 1.006 | 16.1 | marccd |
| 8dyz | I | 1.14 | 1.27 | 24752 | -0.007 | -0.050 | 0.625 | 1.14 | 0.985 | 37.8 | cbf, tetragonal, diffuse |
| 9upt | F | 2.03 | 2.37 | 24477 | -0.036 | -0.046 | 0.322 | 2.03 | 1.057 | 6.5 | SMV, hexagonal |
| 7brr | I | 1.24 | 1.40 | 102801 | -0.024 | -0.044 | 0.265 | 1.24 | 0.981 | 16.4 | h5, monoclinic |
| 6oww | F | 2.83 | 3.84 | 3373 | +0.035 | -0.043 | 0.079 | 2.83 | 0.959 | 12.4 | cbf, monoclinic, pseudo-symmetry |
| 9b22 | I | 1.14 | 1.30 | 96597 | -0.013 | -0.039 | 0.444 | 1.14 | 1.005 | 16.4 | h5, monoclinic |
| 5lzl | F | 2.89 | 3.47 | 21840 | -0.019 | -0.038 | 0.224 | 2.90 | 1.031 | 14.6 | cbf, trigonal |
| 7raa | I | 2.64 | 2.69 | 7522 | -0.068 | -0.037 | 0.156 | 2.64 | 0.994 | 10.4 | cbf |
| 9p7q | I | 1.78 | 2.21 | 12159 | -0.028 | -0.036 | 0.284 | 1.78 | 1.026 | 10.6 | cbf, monoclinic |
| 6rlr | I | 1.94 | 2.00 | 19974 | +0.002 | -0.034 | 0.243 | 1.94 | 1.020 | 16.3 | h5, triclinic, twin |
| 5reo | F | 1.65 | 1.88 | 18391 | -0.032 | -0.034 | 0.352 | 1.64 | 0.996 | 23.3 | cbf, monoclinic |
| 9qvv | I | 2.53 | 2.72 | 16358 | -0.013 | -0.034 | 0.150 | 2.53 | 0.950 | 38.0 | nxs, orthorhombic, pseudo-symmetry |
| 5m17 | I | 0.98 | 1.03 | 185105 | -0.006 | -0.032 | 0.310 | 0.98 | 1.018 | 16.2 | cbf, tetragonal |
| 6oel | I | 2.85 | 3.10 | 13233 | -0.013 | -0.031 | 0.277 | 2.85 | 0.976 | 10.3 | SMV, cubic |
| 8y74 | F | 1.69 | 1.90 | 58040 | -0.010 | -0.028 | 0.288 | 1.69 | 0.963 | 8.8 | h5, monoclinic |
| 4nwv | F | 2.94 | 3.26 | 160555 | -0.017 | -0.028 | 0.211 | 2.94 | 0.986 | 8.4 | marCCD, orthorhombic, large-cell, virus |
| 9zm0 | I | 1.79 | 2.10 | 13858 | -0.016 | -0.028 | 0.113 | 1.80 | 0.991 | 8.9 | h5, monoclinic |
| 6iu8 | I | 2.34 | 2.70 | 15286 | +0.003 | -0.028 | 0.188 | 2.34 | 0.981 | 8.0 | cbf, trigonal |
| 6iu6 | I | 2.37 | 2.90 | 10758 | -0.001 | -0.026 | 0.269 | 2.38 | 1.067 | 6.6 | cbf, trigonal, twin |
| 9gjx | I | 2.07 | 2.40 | 52052 | -0.002 | -0.025 | 0.259 | 2.07 | 1.036 | 39.3 | h5, monoclinic |
| 9zlo | I | 1.56 | 2.00 | 22408 | -0.008 | -0.024 | 0.243 | 1.57 | 1.005 | 23.5 | h5, orthorhombic |
| 9q66 | F | 2.07 | 2.01 | 87801 | -0.019 | -0.024 | - | - | 1.020 | 13.1 | h5, monoclinic |
| 7n2s | I | 2.56 | 2.37 | 10821 | -0.012 | -0.024 | - | - | 1.014 | 14.8 | cbf, monoclinic |
| 6iu9 | I | 2.76 | 3.00 | 9191 | +0.000 | -0.023 | 0.198 | 2.76 | 1.011 | 5.5 | cbf, trigonal, twin |
| 9min | I | 1.95 | 2.05 | 79563 | -0.009 | -0.023 | 0.242 | 1.96 | 0.946 | 10.1 | cbf, orthorhombic |
| 8r5r | F | 2.79 | 3.08 | 12960 | -0.032 | -0.023 | 0.234 | 2.79 | 1.014 | 18.9 | h5, orthorhombic |
| 9h0q | I | 2.11 | 2.55 | 45699 | -0.006 | -0.022 | 0.332 | 2.12 | 0.989 | 18.2 | h5 |
| 9ih9 | F | 1.40 | 1.70 | 78422 | -0.004 | -0.020 | 0.376 | 1.40 | 1.004 | 12.7 | h5, monoclinic |
| 7mzt | I | 3.21 | 4.05 | 8489 | -0.075 | -0.020 | 0.073 | 3.21 | 0.990 | 3.9 | cbf, orthorhombic |
| 9c18 | I | 1.74 | 1.90 | 25041 | -0.001 | -0.019 | 0.260 | 1.74 | 0.971 | 10.5 | h5, triclinic |
| 9crw | I | 2.28 | 2.49 | 53875 | -0.023 | -0.019 | 0.120 | 2.29 | 1.013 | 15.3 | h5, monoclinic |
| 9yl4 | I | 3.61 | 3.70 | 1130 | -0.009 | -0.019 | 0.177 | 3.61 | 0.987 | 9.8 | cbf, orthorhombic |
| 4p8r | F | 2.02 | 2.20 | 66661 | -0.004 | -0.018 | 0.396 | 2.02 | 1.138 | 7.2 | marCCD, hexagonal, large-cell, long-axis |
| 6iu5 | I | 2.12 | 2.25 | 30820 | -0.010 | -0.018 | 0.234 | 2.12 | 1.007 | 8.0 | cbf, trigonal, twin |
| 6fid | F | 1.98 | 2.20 | 10528 | -0.005 | -0.018 | 0.820 | 1.97 | 0.978 | 13.5 | cbf, orthorhombic |
| 6cdl | I | 1.13 | 1.24 | 56393 | -0.004 | -0.017 | 0.609 | 1.12 | 1.012 | 10.0 | marccd |
| 6w75 | F | 1.69 | 1.95 | 99979 | -0.010 | -0.017 | 0.323 | 1.69 | 0.991 | 15.9 | marccd |
| 8xtf | I | 1.84 | 2.13 | 27229 | -0.004 | -0.017 | 0.421 | 1.84 | 0.959 | 7.9 | h5, trigonal |
| 9fhc | F | 1.90 | 2.20 | 76515 | -0.004 | -0.017 | 0.359 | 1.90 | 1.030 | 10.8 | marCCD, cubic |
| 9e2t | I | 2.35 | 2.28 | 31870 | -0.106 | -0.016 | - | - | 0.986 | 6.6 | cbf, triclinic |
| 9gdj | I | 1.39 | 1.47 | 157444 | -0.007 | -0.016 | 0.295 | 1.39 | 1.020 | 12.9 | h5, tetragonal, cdte |
| 6h5t | F | 1.45 | 1.69 | 28184 | -0.006 | -0.014 | 0.348 | 1.46 | 1.056 | 9.3 | marCCD, tetragonal |
| 6p8p | I | 1.45 | 1.64 | 64791 | -0.013 | -0.013 | 0.299 | 1.45 | 1.035 | 16.0 | cbf, tetragonal |
| 5mln | F | 1.27 | 1.59 | 60800 | -0.011 | -0.012 | 0.393 | 1.27 | 1.025 | 21.0 | cbf |
| 6w4h | F | 1.62 | 1.80 | 70331 | -0.003 | -0.012 | 0.411 | 1.62 | 0.995 | 18.5 | marCCD, trigonal |
| 7kcn | I | 1.39 | 1.46 | 43289 | -0.009 | -0.012 | 0.564 | 1.39 | 1.058 | 11.9 | cbf, tetragonal |
| 7q6j | I | 2.00 | 2.20 | 41719 | +0.006 | -0.010 | 0.234 | 2.00 | 0.994 | 10.0 | cbf, orthorhombic, pseudo-symmetry |
| 6rym | I | 1.45 | 1.46 | 17018 | -0.005 | -0.009 | - | - | 1.023 | 22.8 | smv, tetragonal |
| 8dz7 | I | 1.19 | 1.34 | 13603 | -0.002 | -0.008 | 0.808 | 1.19 | 0.988 | 35.1 | cbf, orthorhombic, diffuse |
| 9chw | I | 1.60 | 2.16 | 20358 | -0.005 | -0.008 | 0.652 | 1.60 | 1.004 | 21.2 | marCCD, hexagonal |
| 9jq9 | I | 1.65 | 1.90 | 13865 | +0.002 | -0.007 | 0.504 | 1.65 | 1.005 | 19.3 | cbf, orthorhombic, home-source |
| 7l84 | I | 1.70 | 1.71 | 11375 | -0.001 | -0.007 | - | - | 0.977 | 11.3 | cbf, tetragonal |
| 6wzo | I | 1.04 | 1.42 | 91592 | -0.012 | -0.007 | 0.341 | 1.04 | 0.961 | 16.9 | cbf, triclinic |
| 6o2h | I | 1.10 | 1.21 | 11612 | -0.004 | -0.007 | 0.925 | 1.10 | 1.052 | 31.0 | cbf, triclinic, diffuse |
| 7bgt | I | 1.79 | 1.93 | 33463 | -0.003 | -0.007 | 0.319 | 1.80 | 1.010 | 17.0 | marCCD, triclinic |
| 6gvk | I | 1.42 | 1.55 | 32916 | +0.001 | -0.007 | 0.210 | 1.42 | 0.991 | 19.6 | cbf, monoclinic |
| 7os3 | I | 1.96 | 2.18 | 32896 | +0.010 | -0.006 | 0.418 | 1.95 | 0.984 | 23.9 | cbf, orthorhombic |
| 6i3j | I | 2.33 | 2.59 | 34974 | -0.011 | -0.005 | 0.348 | 2.33 | 1.133 | 7.8 | marCCD, orthorhombic |
| 6s1u | I | 1.76 | 1.90 | 17747 | +0.000 | -0.005 | 0.349 | 1.76 | 0.972 | 13.4 | marccd |
| 6fvz | F | 1.48 | 1.80 | 105993 | -0.016 | -0.005 | 0.392 | 1.48 | 0.992 | 20.8 | cbf, orthorhombic |
| 7atg | I | 0.60 | 0.60 | 54330 | -0.002 | -0.005 | - | - | 1.090 | 23.1 | cbf, orthorhombic |
| 8a1a | F | 1.91 | 2.05 | 101603 | -0.006 | -0.005 | 0.357 | 1.91 | 0.982 | 19.2 | h5, hexagonal |
| 6hv2 | F | 1.40 | 1.71 | 19192 | -0.031 | -0.004 | 0.099 | 1.40 | 0.826 | 14.6 | h5, hexagonal |
| 5ojv | I | 1.85 | 2.06 | 63718 | -0.023 | -0.002 | 0.281 | 1.85 | 1.006 | 12.7 | cbf, orthorhombic, pseudo-symmetry |
| 6pxb | I | 1.41 | 1.75 | 50825 | +0.010 | -0.001 | 0.108 | 1.41 | 0.991 | 12.1 | cbf, trigonal |
| 6cee | I | 1.38 | 1.55 | 14202 | -0.002 | -0.001 | 0.681 | 1.38 | 0.999 | 26.1 | smv, orthorhombic, home-source |
| 7l6j | F | 1.50 | 1.78 | 37485 | -0.002 | -0.001 | 0.415 | 1.50 | 1.012 | 10.5 | marCCD, cubic |
| 5uth | F | 1.72 | 1.95 | 27659 | +0.001 | -0.000 | 0.454 | 1.73 | 0.979 | 10.8 | smv, trigonal, home-source |
| 9i80 | I | 1.59 | 1.95 | 68449 | -0.010 | +0.001 | 0.343 | 1.59 | 1.023 | 6.8 | h5, tetragonal, twin |
| 3ky7 | F | 1.92 | 2.35 | 11401 | +0.002 | +0.002 | 0.184 | 1.92 | 0.992 | 12.2 | marCCD, cubic |
| 9sl0 | I | 1.37 | 1.60 | 67358 | +0.002 | +0.003 | 0.246 | 1.37 | 0.992 | 20.0 | h5, orthorhombic |
| 3inp | I | 1.70 | 2.05 | 26251 | -0.005 | +0.003 | 0.290 | 1.70 | 0.984 | 13.2 | marCCD, cubic |
| 6nen | I | 1.77 | 2.15 | 10259 | +0.003 | +0.003 | 0.325 | 1.77 | 1.007 | 6.1 | smv |
| 8iya | F | 1.90 | 2.43 | 16262 | -0.004 | +0.004 | 0.218 | 1.90 | 1.010 | 5.8 | h5, monoclinic |
| 8tyy | I | 1.27 | 1.68 | 44789 | +0.000 | +0.004 | 0.472 | 1.27 | 0.975 | 16.1 | cbf, cubic |
| 6vww | F | 1.99 | 2.20 | 58979 | -0.003 | +0.004 | 0.345 | 1.98 | 1.025 | 8.0 | cbf, hexagonal, twin |
| 9mh4 | I | 2.78 | 3.05 | 9490 | +0.006 | +0.006 | 0.211 | 2.79 | 1.016 | 13.8 | h5, cubic |
| 7d98 | I | 3.31 | 3.60 | 6283 | +0.006 | +0.006 | 0.243 | 3.30 | 0.990 | 15.5 | cbf, hexagonal, large-cell, long-axis, long-wavelength |
| 7ris | I | 1.51 | 1.72 | 22161 | +0.003 | +0.006 | 0.222 | 1.51 | 0.987 | 30.9 | h5, trigonal |
| 8dqb | I | 2.04 | 2.50 | 19165 | -0.002 | +0.006 | 0.374 | 2.04 | 1.004 | 22.1 | h5, cubic |
| 9vyb | I | 1.67 | 2.12 | 5191 | -0.010 | +0.008 | 0.355 | 1.68 | 0.995 | 22.2 | h5, orthorhombic |
| 7pq7 | F | 1.39 | 1.55 | 51887 | -0.007 | +0.009 | 0.141 | 1.39 | 1.004 | 13.6 | cbf, monoclinic |
| 5vml | F | 1.53 | 1.70 | 26467 | -0.003 | +0.009 | 0.550 | 1.53 | 0.973 | 10.5 | smv, tetragonal, home-source |
| 8v4j | I | 1.10 | 1.30 | 41379 | +0.001 | +0.009 | 0.579 | 1.10 | 0.984 | 21.8 | smv, tetragonal |
| 6cs9 | I | 1.71 | 1.85 | 5090 | -0.000 | +0.009 | 0.277 | 1.71 | 1.023 | 12.9 | smv, monoclinic |
| 6zr0 | F | 1.64 | 1.94 | 40650 | -0.006 | +0.011 | 0.356 | 1.64 | 1.011 | 25.2 | cbf |
| 9zmu | I | 1.71 | 1.98 | 21684 | -0.000 | +0.011 | 0.208 | 1.71 | 0.996 | 11.1 | h5, hexagonal |
| 6v2r | I | 1.38 | 1.57 | 9330 | +0.000 | +0.012 | 0.476 | 1.38 | 0.995 | 26.4 | smv, tetragonal, home-source |
| 6g1f | I | 1.98 | 2.25 | 131737 | -0.001 | +0.012 | 0.289 | 1.98 | 1.018 | 20.8 | cbf |
| 6f3p | F | 1.15 | 1.35 | 235840 | -0.002 | +0.012 | 0.459 | 1.15 | 1.004 | 9.3 | marccd |
| 8egn | F | 1.63 | 1.95 | 38629 | -0.010 | +0.013 | 0.277 | 1.62 | 0.995 | 21.7 | cbf, orthorhombic |
| 7dkp | F | 1.18 | 1.45 | 131351 | +0.003 | +0.014 | 0.631 | 1.18 | 0.987 | 26.4 | h5, monoclinic |
| 36gk | F | 2.10 | 2.28 | 84276 | -0.013 | +0.015 | 0.302 | 2.10 | 1.012 | 11.6 | h5, orthorhombic |
| 8sqq | I | 1.90 | 2.25 | 8697 | +0.006 | +0.016 | 0.329 | 1.90 | 0.941 | 17.8 | h5, cubic |
| 9ig7 | F | 2.02 | 2.60 | 26626 | -0.006 | +0.017 | 0.257 | 2.02 | 1.028 | 11.0 | cbf, orthorhombic |
| 6fwc | F | 1.41 | 1.70 | 126460 | -0.001 | +0.018 | 0.394 | 1.41 | 0.979 | 27.4 | cbf, orthorhombic |
| 8qaw | F | 1.30 | 1.55 | 256134 | +0.001 | +0.018 | 0.354 | 1.30 | 0.968 | 10.8 | cbf, trigonal, long-axis |
| 9bn8 | I | 1.19 | 1.35 | 119114 | -0.001 | +0.019 | 0.462 | 1.19 | 0.977 | 19.8 | h5, tetragonal |
| 4mtk | F | 2.87 | 3.32 | 65045 | +0.009 | +0.019 | 0.243 | 2.87 | 1.035 | 15.6 | cbf, hexagonal, large-cell, long-axis |
| 11if | I | 1.36 | 1.51 | 27273 | -0.004 | +0.020 | 0.271 | 1.36 | 0.981 | 26.0 | h5, tetragonal |
| 7yzx | F | 1.87 | 1.90 | 83105 | -0.029 | +0.021 | 0.288 | 1.87 | 1.023 | 10.5 | cbf, hexagonal |
| 8qj5 | I | 1.43 | 1.63 | 101762 | +0.003 | +0.021 | 0.382 | 1.43 | 1.071 | 8.3 | cbf, monoclinic |
| 9jzo | F | 1.15 | 1.40 | 47878 | +0.001 | +0.022 | 0.774 | 1.15 | 1.050 | 8.3 | cbf, triclinic |
| 5jk4 | I | 0.96 | 1.01 | 134620 | -0.002 | +0.022 | 0.363 | 0.96 | 0.996 | 14.5 | smv, monoclinic |
| 5ebi | F | 0.86 | 1.09 | 39168 | +0.009 | +0.023 | 0.213 | 0.86 | 1.006 | 10.9 | marCCD, monoclinic, twin |
| 8u0i | I | 1.38 | 1.54 | 16737 | +0.007 | +0.023 | 0.337 | 1.38 | 1.014 | 16.4 | cbf, tetragonal |
| 7t5t | I | 1.24 | 1.35 | 101432 | -0.002 | +0.024 | 0.249 | 1.24 | 1.019 | 16.5 | cbf, tetragonal |
| 9fcf | F | 1.78 | 2.36 | 9897 | -0.018 | +0.025 | 0.179 | 1.77 | 0.978 | 7.1 | cbf |
| 8v2t | I | 1.15 | 1.40 | 33174 | +0.005 | +0.025 | 0.416 | 1.15 | 0.959 | 12.3 | cbf, tetragonal |
| 8s38 | F | 1.64 | 1.89 | 121216 | -0.004 | +0.026 | 0.364 | 1.64 | 0.999 | 22.5 | cbf, orthorhombic |
| 8sqt | I | 1.83 | 2.20 | 9296 | -0.002 | +0.026 | 0.306 | 1.83 | 1.037 | 24.1 | h5, cubic |
| 6moj | I | 2.43 | 2.43 | 13971 | -0.050 | +0.026 | - | - | 0.977 | 8.4 | cbf, tetragonal |
| 6h2p_1p89A | F | 1.76 | 1.88 | 85463 | +0.003 | +0.026 | 0.516 | 1.76 | 1.072 | 22.6 | cbf, orthorhombic, long-wavelength, two-wavelength |
| 6pxc | F | 1.43 | 1.60 | 15636 | +0.008 | +0.028 | 0.317 | 1.43 | 1.022 | 10.5 | cbf, orthorhombic |
| 8sqo | I | 1.31 | 1.55 | 33951 | +0.001 | +0.031 | 0.374 | 1.32 | 0.982 | 13.9 | h5, cubic |
| 5nw5 | I | 7.04 | 6.50 | 9932 | -0.042 | +0.031 | - | - | 1.052 | 8.4 | cbf, orthorhombic, low-resolution |
| 9z72 | I | 2.00 | 2.38 | 28228 | +0.008 | +0.032 | 0.275 | 2.00 | 0.996 | 15.0 | cbf, trigonal, long-axis |
| 8t7r | I | 3.30 | 3.84 | 13697 | +0.026 | +0.032 | 0.290 | 3.30 | 1.025 | 10.2 | cbf, monoclinic |
| 5src | I | 0.97 | 1.05 | 138681 | +0.013 | +0.033 | 0.242 | 0.97 | 0.988 | 19.5 | cbf, tetragonal |
| 6ukf | I | 0.95 | 1.00 | 143255 | +0.004 | +0.037 | 0.318 | 0.95 | 0.952 | 9.9 | cbf, monoclinic |
| 8xtg | I | 1.55 | 2.00 | 177630 | -0.004 | +0.037 | 0.291 | 1.55 | 1.001 | 7.6 | cbf, trigonal |
| 9khr | I | 1.40 | 2.00 | 11649 | +0.005 | +0.037 | 0.311 | 1.40 | 0.993 | 9.1 | marCCD, orthorhombic |
| 8pqd | F | 1.31 | 1.50 | 102730 | +0.003 | +0.037 | 0.256 | 1.31 | 1.003 | 14.7 | h5, orthorhombic |
| 9s02 | F | 1.43 | 1.65 | 187371 | -0.009 | +0.038 | 0.244 | 1.43 | 0.966 | 25.6 | h5, orthorhombic |
| 8xte | I | 1.64 | 1.99 | 195244 | +0.004 | +0.039 | 0.306 | 1.64 | 0.998 | 12.4 | cbf, trigonal |
| 9o0h | I | 2.01 | 2.24 | 15449 | +0.028 | +0.040 | 0.283 | 2.02 | 0.985 | 5.4 | cbf, orthorhombic |
| 9ea5 | I | 1.66 | 2.00 | 51522 | +0.009 | +0.041 | 0.320 | 1.66 | 0.986 | 26.8 | cbf, monoclinic |
| 9w3y | I | 1.22 | 1.50 | 61343 | +0.006 | +0.042 | 0.447 | 1.21 | 1.002 | 18.6 | h5, orthorhombic |
| 7ph1 | F | 1.09 | 1.18 | 120936 | -0.008 | +0.042 | 0.370 | 1.09 | 0.997 | 16.1 | cbf, orthorhombic |
| 6h2p_native | F | 1.32 | 1.48 | 188245 | -0.005 | +0.042 | 0.296 | 1.32 | 0.958 | 19.8 | cbf, orthorhombic, two-wavelength |
| 8tha | I | 1.34 | 1.68 | 8018 | +0.001 | +0.042 | 0.325 | 1.34 | 0.973 | 26.2 | cbf, hexagonal |
| 9yzk | I | 3.87 | 4.50 | 13486 | +0.003 | +0.043 | 0.017 | 3.87 | 0.989 | 8.8 | cbf, monoclinic |
| 8sa8 | I | 1.11 | 1.30 | 409825 | +0.007 | +0.045 | 0.482 | 1.11 | 0.981 | 21.7 | h5, monoclinic |
| 8owm | F | 1.50 | 1.70 | 293905 | +0.003 | +0.046 | 0.414 | 1.50 | 0.983 | 21.1 | cbf, triclinic |
| 9gqg | I | 1.82 | 2.00 | 15522 | +0.008 | +0.046 | 0.254 | 1.82 | 1.040 | 11.9 | h5, trigonal |
| 6pb3 | I | 1.84 | 2.05 | 15266 | -0.003 | +0.046 | 0.242 | 1.84 | 0.995 | 24.8 | cbf, hexagonal |
| 8rud | I | 1.65 | 2.10 | 77721 | +0.002 | +0.048 | 0.360 | 1.66 | 0.931 | 12.5 | cbf, monoclinic |
| 9rp9 | I | 1.96 | 2.10 | 19430 | +0.020 | +0.052 | 0.384 | 1.96 | 1.060 | 28.5 | h5, monoclinic |
| 6hwj | I | 1.70 | 1.98 | 52133 | +0.003 | +0.052 | 0.360 | 1.70 | 0.967 | 38.5 | cbf, monoclinic |
| 5cc8 | F | 1.53 | 2.00 | 35124 | +0.051 | +0.052 | 0.577 | 1.53 | 1.015 | 11.6 | smv, orthorhombic, home-source, tncs |
| 8oic | I | 2.34 | 2.51 | 78746 | -0.022 | +0.053 | 0.245 | 2.34 | 0.960 | 19.3 | h5, triclinic |
| 9q41 | I | 1.68 | 1.95 | 42194 | -0.004 | +0.053 | 0.403 | 1.67 | 0.974 | 7.5 | h5, orthorhombic |
| 8v4o | I | 2.12 | 2.70 | 59576 | +0.011 | +0.053 | 0.268 | 2.12 | 0.997 | 15.4 | h5, hexagonal |
| 7orr | I | 1.64 | 1.79 | 16877 | -0.002 | +0.053 | 0.391 | 1.64 | 1.033 | 25.4 | h5, cubic |
| 6p8j | I | 1.35 | 1.47 | 191229 | -0.008 | +0.056 | 0.361 | 1.35 | 0.949 | 9.2 | cbf, monoclinic, pseudo-symmetry |
| 7qis | F | 1.76 | 1.83 | 93162 | +0.014 | +0.056 | 0.271 | 1.76 | 1.031 | 17.2 | cbf, hexagonal |
| 9z44 | I | 6.78 | 7.20 | 1894 | +0.007 | +0.059 | 0.068 | 6.86 | 1.040 | 9.3 | cbf, monoclinic |
| 8agq | I | 0.95 | 1.09 | 98575 | +0.022 | +0.060 | 0.326 | 0.95 | 0.963 | 14.6 | cbf, monoclinic |
| 7n0i | I | 1.64 | 1.80 | 117513 | +0.019 | +0.061 | 0.131 | 1.64 | 1.034 | 10.5 | cbf, orthorhombic, tncs |
| 9fcg | F | 1.38 | 1.54 | 37967 | +0.001 | +0.062 | 0.461 | 1.38 | 1.004 | 9.5 | cbf, tetragonal |
| 6jgj | F | 0.65 | 0.77 | 250602 | -0.029 | +0.063 | 0.372 | 0.65 | 1.116 | 11.5 | cbf, orthorhombic, cdte |
| 7qij | I | 3.62 | 4.10 | 135378 | +0.032 | +0.066 | 0.097 | 3.62 | 0.998 | 9.2 | cbf, orthorhombic |
| 6jgi | I | 0.75 | 0.85 | 187106 | +0.003 | +0.068 | 0.416 | 0.75 | 0.987 | 8.4 | marCCD, orthorhombic |
| 9v16 | I | 2.91 | 3.45 | 35361 | +0.065 | +0.083 | 0.152 | 2.91 | 1.000 | 15.2 | h5, tetragonal, large-cell, long-axis |
| 7rji | I | 1.47 | 1.71 | 16699 | +0.003 | +0.084 | 0.345 | 1.47 | 0.970 | 7.9 | cbf, trigonal |
| 7ou1 | F | 1.39 | 1.65 | 176428 | +0.008 | +0.085 | 0.389 | 1.39 | 0.961 | 9.0 | marccd |
| 5jvn | I | 2.23 | 2.90 | 21045 | +0.028 | +0.086 | 0.226 | 2.24 | 1.029 | 14.9 | cbf, hexagonal |
| 9t6s | I | 1.75 | 2.00 | 25145 | +0.015 | +0.086 | 0.223 | 1.75 | 0.948 | 28.4 | h5, orthorhombic, tncs |
| 6ttn | I | 1.05 | 1.12 | 126145 | +0.021 | +0.092 | 0.288 | 1.05 | 0.984 | 14.5 | cbf, orthorhombic |
| 7k1l | F | 1.91 | 2.25 | 54383 | +0.012 | +0.094 | 0.337 | 1.91 | 1.017 | 9.9 | cbf, hexagonal |
| 8ys9 | I | 1.31 | 1.46 | 75646 | +0.007 | +0.096 | 0.376 | 1.31 | 0.985 | 15.3 | h5, orthorhombic |
| 6toc | I | 1.65 | 1.85 | 6080 | +0.013 | +0.136 | 0.356 | 1.65 | 0.993 | 25.1 | cbf, tetragonal, twin |
| 9i0a | F | 1.80 | 2.22 | 60317 | +0.006 | +0.143 | 0.192 | 1.79 | 0.989 | 11.5 | h5, orthorhombic |
| 8xbp | F | 1.68 | 2.00 | 24156 | +0.015 | +0.236 | 0.105 | 1.68 | 1.065 | 18.8 | h5, monoclinic |
| 5j23 | F | 2.20 | 2.30 | 56769 | +0.196 | +0.323 | 0.420 | 2.20 | 1.012 | 11.5 | marCCD, trigonal, twin |

### Like for like with XDS: the reference-range table

The same merge, binned a second time over XDS's range (--report-resolution; report-only, nothing was processed differently for it), against XDS's CORRECT.LP totals. Where rugnux's own cut is coarser than the reference ('coverage' in the last column), the shells past it are not merged at all: the completeness there is coverage of XDS's range, not a quality loss, and the other rugnux numbers are over the shells it reached. XDS's totals are over its own merged range, which is the reference range except where the reference d_min was derived (see below).

| set | arm | range A | own d_min | compl % (rugnux / XDS) | mult | I/sigma | R_meas | low-res R_meas (to d A) | CC1/2 | CC1/2 noise ratio | ISa | reading |
|:--|:--|:--|--:|:--|:--|--:|:--|:--|:--|--:|:--|:--|
| aspirin_x10sa_20keV | inhouse | 50.000 0.680 | 0.66 | 85.2 / 84.0 | 6.0 / 3.1 | 43.0 | 3.0% / 3.3% | 2.2% / 3.3% (2.04 / 2.01) | 0.9996 / 0.999 | 0.27 | 35.5 / 27.4 | like for like |
| aspirin_x10sa_25keV | inhouse | 50.000 0.550 | 0.53 | 87.6 / 86.6 | 6.0 / 3.1 | 34.6 | 3.1% / 3.4% | 2.2% / 3.2% (1.65 / 1.63) | 0.9996 / 0.999 | 0.27 | 33.5 / 29.2 | like for like |
| citricacid_x10sa_20keV | inhouse | 50.000 0.680 | 0.67 | 82.7 / 82.0 | 5.1 / 3.1 | 42.6 | 4.2% / 4.1% | 5.1% / 5.0% (2.04 / 2.02) | 0.9973 / 0.997 | 0.77 | 22.8 / 20.4 | like for like |
| cytc_x06da_1 | inhouse | 50.000 1.875 | 1.71 | 100.0 / 99.9 | 10.5 / 7.7 | 14.8 | 8.4% / 8.4% | 3.8% / 3.3% (5.59 / 5.58) | 0.9996 / 0.999 | 0.27 | 17.9 / 24.5 | like for like |
| cytc_x06da_2 | inhouse | 50.000 1.690 | 1.57 | 100.0 / 99.9 | 10.2 / 7.8 | 13.4 | 8.9% / 9.7% | 3.4% / 3.2% (5.05 / 5.03) | 0.9996 / 0.999 | 0.27 | 23.3 / 27.0 | like for like |
| cytc_x10sa | inhouse | 50.000 2.039 | 1.96 | 99.9 / 99.8 | 10.6 / 10.7 | 9.5 | 17.9% / 23.2% | 3.9% / 3.6% (6.08 / 6.05) | 0.9991 / 0.999 | 0.60 | 26.8 / 31.8 | like for like |
| cytc_x10sa_mr | inhouse | 50.000 1.800 | 1.72 | 100.0 / 99.9 | 10.5 / 10.5 | 9.9 | 12.4% / 13.9% | 3.9% / 3.7% (5.37 / 5.36) | 0.9993 / 0.999 | 0.47 | 16.0 / 22.1 | like for like |
| hepes_x10sa_20keV | inhouse | 50.000 0.680 | 0.66 | 93.0 / 91.8 | 10.4 / 5.7 | 78.1 | 2.7% / 3.1% | 3.7% / 3.7% (2.04 / 2.00) | 0.9994 / 0.999 | 0.40 | 37.0 / 28.5 | like for like |
| insu_H_x06da_notwin | inhouse | 50.000 1.544 | 1.41 | 98.7 / 97.4 | 4.8 / 3.5 | 15.5 | 6.0% / 6.8% | 4.3% / 4.5% (4.61 / 4.61) | 0.9988 / 0.998 | 0.48 | 20.6 / 17.7 | like for like |
| insu_H_x06da_twin | inhouse | 50.000 1.455 | 1.38 | 96.8 / 95.0 | 4.5 / 3.6 | 8.0 | 12.8% / 11.8% | 10.9% / 10.6% (4.35 / 4.34) | 0.9865 / 0.988 | 1.08 | 6.2 / 6.8 | like for like |
| insu_I_x06da_13keV | inhouse | 50.000 1.635 | 1.46 | 100.0 / 100.0 | 20.2 / 17.2 | 9.6 | 27.2% / 27.9% | 8.1% / 9.3% (4.88 / 4.85) | 0.9983 / 0.998 | 0.68 | 30.2 / 18.8 | like for like |
| insu_I_x06da_5keV | inhouse | 50.000 2.450 | 2.43 | 95.8 / 91.7 | 15.4 / 11.2 | 33.8 | 6.2% / 7.3% | 4.4% / 4.8% (7.28 / 7.21) | 0.9994 / 0.999 | 0.40 | 27.9 / 17.5 | like for like |
| insu_I_x06da_5keV_2 | inhouse | 50.000 2.450 | 2.43 | 96.3 / 91.8 | 15.9 / 12.7 | 29.2 | 7.4% / 7.6% | 5.1% / 4.8% (7.28 / 7.21) | 0.9994 / 0.999 | 0.40 | 32.6 / 20.0 | like for like |
| insu_I_x06da_6keV | inhouse | 50.000 2.040 | 2.02 | 94.9 / 92.4 | 15.5 / 12.4 | 34.5 | 5.9% / 6.5% | 4.8% / 4.7% (6.08 / 6.03) | 0.9995 / 0.999 | 0.33 | 20.6 / 17.9 | like for like |
| insu_I_x06da_low_isa | inhouse | 50.000 1.300 | 1.47 | 66.2 / 90.8 | 10.8 / 13.3 | 11.7 | 12.7% / 22.0% | 4.0% / 16.7% (3.89 / 3.92) | 0.9992 / 0.998 | 0.32 | 28.8 / 4.2 | coverage: own cut 1.47 A is coarser than the reference, 1 shell(s) not merged |
| insu_I_x06da_ref | inhouse | 50.000 1.621 | 1.41 | 100.0 / 100.0 | 15.9 / 13.8 | 17.3 | 24.5% / 34.9% | 5.8% / 14.3% (4.84 / 4.82) | 0.9993 / 0.998 | 0.28 | 33.3 / 25.1 | like for like |
| insu_I_x06da_weak | inhouse | 999.000 1.080 | 1.63 | 29.4 / 92.4 | 40.0 / 29.0 | 15.4 | 17.1% / 40.1% | 6.3% / 5.4% (3.24 / 3.22) | 0.9997 / 0.999 | 0.20 | 14.6 / 18.9 | coverage: own cut 1.63 A is coarser than the reference, 5 shell(s) not merged |
| kdp_x10sa_20keV | inhouse | 50.000 0.740 | 0.66 | 100.0 / 99.2 | 10.3 / 6.1 | 44.7 | 5.3% / 24.1% | 4.8% / 17.2% (2.22 / 2.06) | 0.9987 / 0.969 | 0.04 | 24.9 / 4.1 | like for like |
| lysoI_micromax_mono | inhouse | 50.000 1.650 | 1.37 | 100.0 / 100.0 | 6.5 / 6.8 | 21.7 | 5.8% / 6.8% | 3.0% / 2.8% (4.93 / 4.99) | 0.9994 / 0.999 | 0.40 | 38.4 / 31.4 | like for like |
| lysoI_micromax_pink | inhouse | 50.000 1.650 | 1.39 | 100.0 / 100.0 | 6.5 / 6.8 | 20.2 | 6.6% / 7.9% | 3.2% / 2.8% (4.93 / 4.99) | 0.9993 / 0.999 | 0.47 | 36.4 / 29.2 | like for like |
| lyso_micromax_mono | inhouse | 50.000 1.500 | 1.18 | 100.0 / 100.0 | 6.0 / 6.2 | 24.9 | 4.7% / 4.7% | 2.5% / 2.3% (4.48 / 4.54) | 0.9996 / 1.000 | 0.80 | 42.2 / 39.9 | like for like |
| lyso_micromax_pink | inhouse | 50.000 1.450 | 1.20 | 99.9 / 99.9 | 5.8 / 6.0 | 21.8 | 4.9% / 5.1% | 2.4% / 2.2% (4.34 / 4.39) | 0.9995 / 1.000 | 1.00 | 42.2 / 37.4 | like for like |
| lyso_x06da_5keV | inhouse | 50.000 2.450 | 2.44 | 88.0 / 86.4 | 11.1 / 8.8 | 34.1 | 5.7% / 6.4% | 5.4% / 4.7% (7.28 / 7.22) | 0.9991 / 0.998 | 0.36 | 26.9 / 19.4 | like for like |
| lyso_x06da_atten_wedge | inhouse | 50.000 1.264 | 1.20 | 100.0 / 99.9 | 13.0 / 11.0 | 8.6 | 43.3% / 23.9% | 7.2% / 6.9% (3.78 / 3.76) | 0.9979 / 0.998 | 0.84 | 13.4 / 16.6 | like for like |
| lyso_x06da_half_image | inhouse | 50.000 1.650 | 1.58 | 99.9 / 99.6 | 5.1 / 5.3 | 3.2 | 75.0% / 59.5% | 22.0% / 25.8% (4.93 / 4.91) | 0.9125 / 0.958 | 2.16 | 4.3 / 6.6 | like for like |
| lyso_x06da_ice | inhouse | 50.000 1.431 | 1.33 | 100.0 / 100.0 | 10.5 / 11.9 | 9.4 | 16.4% / 21.9% | 4.6% / 5.5% (4.28 / 4.26) | 0.9986 / 0.998 | 0.56 | 23.6 / 23.3 | like for like |
| lyso_x06da_ref | inhouse | 50.000 1.200 | 0.99 | 100.0 / 100.0 | 13.8 / 13.8 | 36.2 | 4.3% / 4.5% | 2.6% / 2.9% (3.59 / 3.58) | 0.9998 / 1.000 | 0.40 | 30.4 / 28.3 | like for like |
| lyso_x10sa_90deg_1 | inhouse | 50.000 1.966 | 1.82 | 100.0 / 99.3 | 3.5 / 3.5 | 6.9 | 15.2% / 18.2% | 4.5% / 4.9% (5.86 / 5.83) | 0.9956 / 0.995 | 0.80 | 20.8 / 20.8 | like for like |
| lyso_x10sa_90deg_2 | inhouse | 50.000 1.973 | 1.85 | 100.0 / 99.3 | 3.5 / 3.5 | 6.8 | 15.1% / 18.0% | 4.6% / 5.1% (5.88 / 5.86) | 0.9955 / 0.994 | 0.69 | 19.6 / 18.1 | like for like |
| lyso_x10sa_strong | inhouse | 999.000 1.180 | 1.34 | 67.9 / 65.8 | 19.0 / 11.5 | 9.4 | 15.1% / 11.2% | 10.7% / 7.7% (3.54 / 3.52) | 0.9955 / 0.998 | 1.80 | 5.7 / 8.6 | coverage: own cut 1.34 A is coarser than the reference, 2 shell(s) not merged |
| myob_x06da | inhouse | 50.000 1.422 | 1.24 | 99.8 / 99.4 | 3.5 / 3.5 | 7.2 | 12.7% / 23.2% | 4.4% / 10.5% (4.25 / 4.23) | 0.9964 / 0.987 | 0.26 | 23.8 / 7.6 | like for like |
| myob_x06da_powder_1 | inhouse | 50.000 1.495 | 1.71 | 67.8 / 74.2 | 5.8 / 2.9 | 1.8 | 87.2% / 49.3% | 22.8% / 12.5% (4.47 / 4.44) | 0.8425 / 0.966 | 5.23 | 2.6 / 5.5 | coverage: own cut 1.71 A is coarser than the reference, 2 shell(s) not merged |
| myob_x06da_powder_2 | inhouse | 999.000 0.990 | 1.54 | 27.1 / 58.0 | 5.5 / 4.7 | 1.1 | 107.5% / 110.6% | 41.8% / 70.6% (2.97 / 2.98) | 0.9102 / 0.655 | 0.19 | 3.3 / 2.2 | coverage: own cut 1.54 A is coarser than the reference, 5 shell(s) not merged |
| myob_x06da_sparse | inhouse | 50.000 2.000 | 1.80 | 100.0 / 73.7 | 5.4 / 5.2 | 4.8 | 30.3% / 32.6% | 12.4% / 14.6% (5.96 / 5.92) | 0.9404 / 0.972 | 2.16 | 5.9 / 5.5 | like for like |
| myob_x06da_split | inhouse | 50.000 1.506 | 1.79 | 59.4 / 77.7 | 5.8 / 4.4 | 1.7 | 102.7% / 57.7% | 24.2% / 9.1% (4.50 / 4.48) | 0.5833 / 0.984 | 42.58 | 2.6 / 12.4 | coverage: own cut 1.79 A is coarser than the reference, 2 shell(s) not merged |
| myob_x10sa | inhouse | 50.000 1.742 | 1.55 | 98.1 / 97.7 | 3.2 / 3.3 | 6.0 | 15.4% / 24.7% | 7.7% / 18.6% (5.20 / 5.16) | 0.9899 / 0.965 | 0.28 | 11.1 / 5.2 | like for like |
| thau_bl1a_3p8keV | inhouse | 100.000 3.100 | 3.02 | 93.6 / 92.2 | 9.1 / 7.9 | 31.9 | 6.1% / 5.7% | 5.5% / 3.9% (9.26 / 9.23) | 0.9973 / 0.997 | 0.77 | 31.5 / 30.8 | like for like |
| thau_bl1a_4p6keV | inhouse | 100.000 2.530 | 2.47 | 93.2 / 92.0 | 9.1 / 7.9 | 26.8 | 6.5% / 6.2% | 5.2% / 3.9% (7.57 / 7.56) | 0.9977 / 0.998 | 0.92 | 34.3 / 35.6 | like for like |
| thau_bl1a_6p5keV | inhouse | 100.000 1.780 | 1.74 | 93.2 / 91.8 | 9.0 / 8.0 | 19.5 | 7.3% / 7.2% | 4.7% / 4.1% (5.33 / 5.33) | 0.9988 / 0.999 | 0.80 | 43.0 / 34.5 | like for like |
| thau_micromax_pink | inhouse | 50.000 1.400 | 1.24 | 99.0 / 98.5 | 9.5 / 9.4 | 15.3 | 8.7% / 8.0% | 4.9% / 4.0% (4.19 / 4.17) | 0.9991 / 0.999 | 0.60 | 15.8 / 21.2 | like for like |
| thau_x10sa_0p1deg | inhouse | 50.000 2.197 | 1.89 | 99.5 / 99.0 | 11.4 / 11.4 | 12.4 | 13.8% / 23.0% | 6.7% / 10.4% (6.54 / 6.51) | 0.9980 / 0.997 | 0.57 | 10.9 / 9.2 | like for like |
| thau_x10sa_16keV | inhouse | 50.000 1.300 | 1.22 | 94.3 / 94.3 | 18.5 / 18.4 | 24.8 | 7.1% / 7.2% | 2.8% / 2.7% (3.89 / 3.89) | 0.9997 / 1.000 | 0.60 | 52.3 / 44.5 | like for like |
| thau_x10sa_injection | inhouse | 50.000 1.280 | 1.26 | 86.3 / 86.2 | 10.1 / 10.0 | 37.2 | 3.9% / 3.7% | 2.6% / 2.2% (3.83 / 3.83) | 0.9998 / 1.000 | 0.40 | 32.9 / 36.2 | like for like |
| yag_x10sa_20keV | inhouse | 50.000 0.680 | 0.66 | 99.6 / 99.0 | 36.3 / 28.4 | 21.6 | 40.1% / 43.2% | 44.7% / 43.6% (2.04 / 1.99) | 0.9117 / 0.947 | 1.71 | 2.9 / 3.2 | like for like |

Data quality is not scored; this table is for a human to judge. CC1/2 = S / (S + E) (signal and half-set error variances), so 1 / CC1/2 - 1 = E / S is the half-set noise; the noise ratio is rugnux's over XDS's, with XDS's CC1/2 taken at the bottom of its printed rounding (-0.0005); 2 would mean noisier than XDS's merge with half its observations. The low-resolution R_meas is the lowest shell of each table (the shells are XDS's, so both cover the same reflections); reported like everything here.

### Small molecules: SHELXL refinement of the published structure

The set's structure from the Crystallography Open Database (COD id) refined against our p.hkl by SHELXL with one fixed recipe (shelx_check.py: data reindexed into the COD setting, non-H anisotropic, H fixed at the COD positions, EXTI refined, three rounds with the weights SHELXL suggests, MERG 2), the way a chemical crystallographer judges data. WGHT a near its 0.2 ceiling and a large EXTI mean the strong reflections or the sigmas are off; K top is <Fo2>/<Fc2> of SHELXL's strongest analysis-of-variance bin (below 1: strong reflections read low). Fixed-model R1(F) scores the data against |Fc| of the COD model as published, one scale, nothing refined. R(int) means something only for unmerged data. Reported, never scored.

| set | arm | COD | own d_min | R1 >4sig (n) | wR2 | GooF | EXTI | WGHT a / b | peak / hole e/A3 | R(int) / R(sigma) | K top | fixed-model R1(F) | status |
|:--|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|:--|
| cytidine | open | 2001311 | 0.58 | 0.0631 (3511) | 0.1802 | 1.075 | 0.052 | 0.036 / 0.18 | 0.30 / -0.26 | 0.0811 / 0.0884 | 1.013 | 0.1176 | ok |
| dnba | open | 4510615 | 0.81 | 0.0268 (1171) | 0.0709 | 1.070 | 0.003 | 0.030 / 1.86 | 0.21 / -0.21 | 0.0199 / 0.0218 | 1.008 | 0.0789 | ok |
| lalanine | open | 2311261 | 0.65 | 0.0312 (1073) | 0.0946 | 1.151 | 0.000 | 0.054 / 0.09 | 0.21 / -0.24 | 0.0179 / 0.0213 | 1.017 | 0.0420 | ok |
| metformin | open | 2108029 | 0.51 | 0.0326 (4454) | 0.1030 | 1.123 | 0.000 | 0.047 / 0.38 | 0.64 / -0.37 | 0.0285 / 0.0205 | 1.010 | 0.0379 | ok |
| nidppe | open | 2012031 | 0.51 | 0.0421 (9285) | 0.1053 | 1.037 | 0.004 | 0.039 / 0.53 | 0.63 / -0.72 | 0.0738 / 0.0533 | 0.993 | 0.1540 | ok |
| aspirin_x10sa_20keV | inhouse | 7050897 | 0.66 | 0.0370 (2286) | 0.1152 | 1.128 | 0.010 | 0.059 / 0.31 | 0.40 / -0.38 | 0.0272 / 0.0172 | 1.006 | 0.0821 | ok |
| aspirin_x10sa_25keV | inhouse | 7050897 | 0.53 | 0.0361 (4374) | 0.1188 | 1.073 | 0.011 | 0.073 / 0.10 | 0.59 / -0.45 | 0.0288 / 0.0185 | 1.008 | 0.0942 | ok |
| citricacid_x10sa_20keV | inhouse | 5000063 | 0.67 | 0.0393 (2086) | 0.1061 | 1.099 | 0.180 | 0.052 / 0.39 | 0.40 / -0.26 | 0.0370 / 0.0290 | 1.013 | 0.2733 | ok |
| hepes_x10sa_20keV | inhouse | 2224210 | 0.66 | 0.0307 (3354) | 0.0862 | 1.062 | 0.048 | 0.051 / 0.70 | 0.42 / -0.53 | 0.0260 / 0.0127 | 1.013 | 0.0424 | ok |
| kdp_x10sa_20keV | inhouse | 9009999 | 0.66 | 0.0475 (305) | 0.1206 | 1.378 | 0.027 | 0.000 / 6.36 | 0.80 / -0.74 | 0.0522 / 0.0250 | 0.990 | 0.2662 | ok |
| lcystine_x10sa_20keV | inhouse | 1513328 | 0.67 | 0.1239 (1163) | 0.3341 | 1.090 | 0.000 | 0.169 / 7.58 | 1.12 / -0.99 | 0.3860 / 0.1431 | 1.265 | 0.2005 | ok |
| lcystine_x10sa_25keV | inhouse | 1513328 | 0.53 | 0.1153 (2237) | 0.3219 | 1.104 | 0.000 | 0.148 / 5.10 | 2.13 / -2.22 | 0.2283 / 0.0933 | 1.073 | 0.2269 | ok |
| yag_x10sa_20keV | inhouse | 2003066 | 0.66 | 0.1014 (245) | 0.2386 | 1.111 | 0.531 | 0.176 / 23.18 | 2.64 / -4.71 | 0.5121 / 0.1060 | 0.842 | 0.1702 | ok |

XDS merged past its own signal (CC1/2 of its finest shell not significant), so the reference d_min is where XDS's CC1/2 falls through 0.30, and that is also the d_min of the reference-range table: cytc_x10sa (XDS range 2.04 A, reference 2.27 A); cytc_x10sa_mr (XDS range 1.80 A, reference 1.98 A); insu_I_x06da_weak (XDS range 1.08 A, reference 1.81 A); lyso_x10sa_strong (XDS range 1.18 A, reference 1.24 A). XDS's pooled R_meas, CC1/2 and completeness are over its whole range.

### Failures

| set | arm | cause | reason |
|:--|:--|:--|:--|
| 5cc8 | open | sym_screw | P 21 21 21 vs reference P 21 21 2 |
| 5ebi | open | sym_over | C 2 2 21 vs reference P 1 21 1 |
| 9hnc | open | sym_screw | P 1 21 1 vs reference P 1 2 1 |
| 4bwl | open | sym_over | C 2 2 21 vs reference P 1 21 1 |
| 2wnq | open | sym_over | C 2 2 21 vs reference P 1 21 1 |

Not scored: 7k1l (P 6 vs reference P 63: the screw along c is undeterminable from these data (offered P 61 | P 65 | P 62 | P 64 | P 63)); 7mzt (P 21 21 21 vs reference P 21 21 2: the screw along c is undeterminable from these data (offered P 21 21 2)); cuhf2 (no reference to score against); 5ky6 (P 1 2 1 vs reference P 1 21 1: the screw along b is undeterminable from these data (offered P 1 21 1)); 8c3e (P 3 2 1 vs reference P 31 2 1: the screw along c is undeterminable from these data (offered P 31 2 1 | P 32 2 1))

### Accepted alternatives

5 of the passes above are rows that accept more than one reference: the deposition and our reduction disagree, the disagreement is real, and no test available to us settles it, so either answer passes as long as the program picks one of them. These are open questions, not errors attributed to the deposition; the manifest's `ref` keeps the deposited values verbatim in every one of them.

- 6oww (open): we report P 41 21 2, the reference is P 1 21 1; accepted as P 41 21 2. OPEN QUESTION, both accepted. The deposited 8-chain P 1 21 1 model obeys a 4-fold (0.13-0.16 A) and a 2-fold (0.10 A), and its |Fc|^2 correlate across the added 422 operators at 1.00/0.98/0.97. POINTLESS reads 4/mmm on our observations (0.98) and on the depositor's amplitudes (0.999). ZANUDA 1.097 with the deposited model prefers P 43 21 2 on our data (three free sets, R-free 0.414-0.430 against 0.435-0.447) and on the depositor's (0.333 against 0.359). A higher symmetry is consistent with our data and the model; the model's hand is P 43 21 2. An exact pseudo-symmetry may explain this (evidence: tools/battery/symmetry/6oww)
- 6pxb (open): we report P 31 1 2, the reference is P 32; accepted as P 32 1 2. The deposition merged in point group 3 (its 55502 unique reflections to 1.747 A are what Laue class -3 holds, twice what -3 1 m would) and refined six chains in P 32. The intensities read point group 312 instead: the three added two-folds correlate at 0.98-0.99, at or above the three-folds nobody disputes (0.98), against 0.37-0.40 for the 321 and 622 operators, POINTLESS on our P1 merge picks P -3 1 m (likelihood 1.000), and the reflections centric in 312 but not in 3 are distributed as centric (+435 nats), which a twin law cannot produce. Against that, the deposited chains pair under the added two-fold at 0.3-0.7 A, more than coordinate error at 1.75 A, and the model tells the two indexings apart (R 0.22 against 0.25), so the two-fold may be a near-exact non-crystallographic one; ZANUDA 1.097 with the deposited model keeps P 32 on our data (three free sets) and the depositor's; the model refined in P 32 1 2 reaches R-free 0.49-0.53 against 0.33-0.37. Neither answer is established, so both are accepted; P 31 1 2, which the data cannot separate from P 32 1 2, is accepted as its hand
- 6toc (open): we report P 42 2 2, the reference is P 42; accepted as P 42 2 2. Our reduction and an independent POINTLESS run on our own P1 merge both read point group 422, and the deposited asymmetric unit's two chains are related by the very two-fold the higher group adds, to 0.16 A CA RMSD over 43 residues - coordinate error at 1.85 A. Merging in P 42 2 2 costs 0.0006 in R_meas for 1.75x the multiplicity and correlates better with the deposited model (0.9802 vs 0.9764). The refinement test is NOT unanimous: ZANUDA 1.097 prefers P 42 2 2 on all four data sets tried (ours with three free sets, the depositor's), but R-free favours P 42 2 2 once by 0.008 and P 42 three times by 0.015-0.018, while an independent Refmac 5.8.0431 comparison on a symmetry-consistent free set puts P 42 ahead by 0.004-0.020 depending on cycle count - less than the spread between refinement protocols. Neither answer is established: a pseudo-symmetry too exact for any test we have remains a live explanation, and so does the deposited assignment. Either is accepted
- 8xte (open): we report P 31 2 1, the reference is P 32; accepted as P 31 2 1. The evidence favours the higher group here. The twin-immune centric zone of the added two-folds - reflections the higher group makes centric, which are their own twin mates and so cannot be made to read centric by a merohedral twin law - gives <|E^2-1|> = 0.946 +/- 0.012 against a centric expectation of 0.968 and an acentric 0.736, at +707 nats. Re-refinement on a shared free set with the twin law removed from both sides favours P 3_2 2 1 (0.2177/0.2322) over P 3_2 (0.2460/0.2612), and the deposited entry's published R values reproduce only with an undeclared twin law h,-h-k,-l at alpha = 0.50, which is itself a 321-symmetric target. No refinement R can close the question in principle, because a merohedral twin at exactly alpha = 0.5 and true 321 predict identical intensities; the case rests on the centric zone. ZANUDA 1.097 keeps P 32: the deposited chains are 6.1 A from the 321 symmetry and refine to R-free 0.54-0.57 in P 32 2 1; the deposited model gives the higher group no support. Both answers are accepted, neither established
- 8xtg (open): we report P 31 2 1, the reference is P 32; accepted as P 31 2 1. The evidence favours the DEPOSITION here, and this row must not be read as the 8xte one. Every correlation-based instrument we have - our own operator correlations, POINTLESS (0.85 on our P1 merge) - reads point group 321, but our own twin-immune centric-zone test, the only one that separates real symmetry from pseudo-symmetry, read <|E^2-1|> = 0.869 at -44.9 nats against the promotion when it assumed an untwinned zone; read at the fraction of the crystal's other twin laws (rc174) it now favours the promotion, with an L-test twin fraction of 0.20-0.26. Whether this crystal is partially twinned or purely pseudo-symmetric is not established. ZANUDA 1.097 prefers P 32 2 1 on all four data sets (model within 1.2 A of it), while R-free favours P 32 by 0.006-0.019 on each. Both answers are accepted, the deposition being the better supported

### Per set

Space group: on the open arm the data's own determination. Where --model put the model's enantiomorph on the label, the label is in the note and the group scored is the search's.

R_free and R_work describe one run against its model and do not carry across runs: the model is scaled to the data by an overall factor and an anisotropic B, so whatever the amplitudes' radial profile does that this shape cannot follow is reported as R, and a change in the profile alone moves R_free further than a real change in the data does. R_model (shell-scaled) is the same R with one free scale per resolution shell removing exactly that, over every reflection rather than the free 5%, and it is the column to read in a delta table. Radial misfit is how big that per-shell rescale had to be (the RMS of its logarithm): when it moves between two runs, R_free between them means little. Both are reported for a human to judge; nothing is scored on them.

Anom. sigma is the anomalous difference map (F+ - F- on the model's phases) read at the model's anomalous scatterers - every atom from phosphorus up: the S of Met and Cys, metals, Cl, I - and averaged, in units of the map's r.m.s.: how much anomalous signal the merge carries, on the model's yardstick. Reported, never scored.

| set | arm | verdict | space group | ref | cell dev % | V ratio | d_min | ref d_min | gain | compl % | mult | R_meas | low-res R_meas | CC1/2 | ISa | ref ISa | idx | R_model (shell-scaled) | radial misfit | CC model | R_free (within-run) | R_work | dep R_free | R_free ratio | anom. sigma | REFMAC R_free | REFMAC dep data | REFMAC ratio | dCC dep. outer | model fit | time s | note |
|:--|:--|:--|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|:--|
| 11if | open | pass | P 41 | P 43 | 0.14 | 0.998 | 1.36 | 1.51 | +9.9% | 88.6 | 11.1 | 4.8% | 2.8% | 1.000 | 26.0 | - | - | 0.192 | 0.140 | 0.966 | 0.189 | 0.198 | 0.210 | 0.899 | 3.030 | 0.229 | 0.233 | 0.981 | 0.020 | ACCEPTED | 7 | P 41 vs reference P 43 (hand only (needs anomalous)); labelled P 43 from the model |
| 2wnn | open | pass | P 1 21 1 | P 1 21 1 | 0.09 | 1.003 | 1.43 | 1.65 | +13.3% | 72.2 | 3.6 | 6.7% | 4.2% | 0.998 | 15.2 | - | - | 0.279 | 0.187 | 0.914 | 0.287 | 0.284 | 0.249 | 1.154 | 1.040 | 0.254 | 0.314 | 0.807 | -0.348 | ACCEPTED | 28 |  |
| 2wnq | open | fail | C 2 2 21 | P 1 21 1 | 68.38 | 0.996 | 1.65 | 1.80 | +8.4% | 96.8 | 7.1 | 10.9% | 5.8% | 0.997 | 10.6 | - | - | 0.536 | 0.183 | 0.334 | 0.536 | 0.545 | 0.253 | 2.119 | -0.080 | 0.275 | 0.260 | 1.057 | -0.550 | REJECTED | 23 | C 2 2 21 vs reference P 1 21 1 |
| 2wnz | open | pass | P 1 21 1 | P 1 21 1 | 0.20 | 1.002 | 1.83 | 1.85 | +0.8% | 99.6 | 3.7 | 11.1% | 3.6% | 0.997 | 17.3 | - | - | 0.203 | 0.222 | 0.937 | 0.229 | 0.232 | 0.225 | 1.014 | 1.010 | 0.250 | 0.229 | 1.091 | -0.331 | ACCEPTED | 20 |  |
| 2xfw | open | pass | P 1 21 1 | P 1 21 1 | 0.06 | 1.000 | 1.54 | 1.65 | +6.8% | 99.7 | 3.7 | 14.1% | 4.1% | 0.996 | 15.3 | - | - | 0.198 | 0.159 | 0.953 | 0.218 | 0.217 | 0.182 | 1.203 | 1.180 | 0.212 | 0.186 | 1.143 | -0.451 | ACCEPTED | 41 |  |
| 36gk | open | pass | I 2 2 2 | I 2 2 2 | 0.08 | 0.999 | 2.10 | 2.28 | +7.8% | 99.7 | 13.8 | 15.8% | 7.4% | 0.998 | 11.6 | - | - | 0.202 | 0.115 | 0.951 | 0.203 | 0.212 | 0.223 | 0.913 | 2.810 | 0.255 | 0.252 | 1.012 | 0.015 | ACCEPTED | 22 |  |
| 3inp | open | pass | F 41 3 2 | F 41 3 2 | 0.04 | 1.001 | 1.70 | 2.05 | +17.0% | 99.7 | 18.7 | 10.5% | 5.5% | 0.999 | 13.2 | - | - | 0.237 | 0.083 | 0.951 | 0.239 | 0.240 | 0.177 | 1.352 | 3.150 | 0.240 | 0.244 | 0.984 | 0.003 | ACCEPTED | 24 |  |
| 3ky7 | open | pass | P 43 3 2 | P 43 3 2 | 0.03 | 1.001 | 1.92 | 2.35 | +18.3% | 99.7 | 25.7 | 10.6% | 5.8% | 0.999 | 12.2 | - | - | 0.339 | 0.051 | 0.899 | 0.334 | 0.341 | 0.255 | 1.310 | 0.380 | 0.352 | 0.355 | 0.992 | 0.002 | ACCEPTED | 18 |  |
| 3mc4 | open | pass | R 3:H | H 3 | 0.13 | 0.997 | 1.73 | 1.95 | +11.3% | 91.1 | 4.1 | 11.2% | 8.0% | 0.996 | 11.6 | - | - | 0.250 | 0.092 | 0.903 | 0.253 | 0.253 | 0.156 | 1.622 | 1.260 | 0.260 | 0.191 | 1.360 | -0.373 | ACCEPTED | 5 | reference mismatch: the frames are a crystal twinned ~30% (law k,h,-l, confirmed with XDS on the same frames); the deposited data are an untwinned crystal of the same form |
| 3meb | open | pass | P 1 21 1 | P 1 21 1 | 0.91 | 0.983 | 1.63 | 1.90 | +14.3% | 78.7 | 1.9 | 18.8% | 9.3% | 0.985 | 12.4 | - | - | 0.232 | 0.157 | 0.951 | 0.237 | 0.241 | 0.214 | 1.109 | -0.430 | 0.240 | 0.226 | 1.062 | -0.145 | ACCEPTED | 7 |  |
| 3p85 | open | pass | P 63 2 2 | P 63 2 2 | 0.46 | 1.007 | 1.62 | 1.90 | +14.7% | 87.2 | 12.4 | 11.9% | 9.3% | 0.998 | 8.5 | - | - | 0.202 | 0.138 | 0.955 | 0.203 | 0.206 | 0.216 | 0.939 | 10.040 | 0.218 | 0.227 | 0.957 | -0.362 | ACCEPTED | 8 |  |
| 3r6o | open | pass | I 41 | I 41 | 0.44 | 0.990 | 1.67 | 1.95 | +14.4% | 94.8 | 4.6 | 13.0% | 9.3% | 0.995 | 8.4 | - | - | 0.262 | 0.084 | 0.897 | 0.257 | 0.265 | 0.185 | 1.390 | 1.610 | 0.259 | 0.223 | 1.165 | -0.599 | ACCEPTED | 5 | reference mismatch: the frames are a crystal twinned ~30% (law k,h,-l, confirmed with XDS on the same frames); the deposited data are an untwinned crystal of the same form |
| 4bwl | open | fail | C 2 2 21 | P 1 21 1 | 72.05 | 1.004 | 1.68 | 2.00 | +15.9% | 99.4 | 7.0 | 14.6% | 6.0% | 0.998 | 13.7 | - | - | 0.522 | 0.126 | 0.388 | 0.530 | 0.525 | 0.235 | 2.257 | 0.120 | 0.234 | 0.227 | 1.033 | -0.522 | REJECTED | 22 | C 2 2 21 vs reference P 1 21 1 |
| 4mtk | open | pass | P 61 | P 61 | 0.02 | 1.000 | 2.87 | 3.32 | +13.7% | 99.3 | 8.8 | 21.5% | 5.7% | 0.991 | 15.6 | - | - | 0.219 | 0.159 | 0.900 | 0.243 | 0.241 | 0.195 | 1.242 | 0.370 | 0.242 | 0.233 | 1.035 | 0.019 | ACCEPTED | 18 |  |
| 4nwv | open | pass | I 2 2 2 | I 2 2 2 | 0.31 | 1.009 | 2.94 | 3.25 | +9.5% | 98.9 | 4.3 | 47.0% | 10.6% | 0.968 | 8.4 | - | - | 0.293 | 0.079 | 0.824 | 0.297 | 0.298 | 0.279 | 1.065 | 0.440 | 0.260 | 0.263 | 0.986 | -0.028 | ACCEPTED | 70 |  |
| 4p8r | open | pass | P 61 2 2 | P 65 2 2 | 0.06 | 0.998 | 2.02 | 2.20 | +8.0% | 89.5 | 12.3 | 15.2% | 15.8% | 0.995 | 7.2 | - | - | 0.175 | 0.197 | 0.893 | 0.216 | 0.218 | 0.197 | 1.093 | 1.080 | 0.252 | 0.222 | 1.138 | -0.018 | ACCEPTED | 27 | P 61 2 2 vs reference P 65 2 2 (hand only (needs anomalous)); labelled P 65 2 2 from the model |
| 5cc8 | open | fail | P 21 21 21 | P 21 21 2 | 0.07 | 0.999 | 1.53 | 1.75 | +12.6% | 80.0 | 4.4 | 8.3% | 6.6% | 0.997 | 11.6 | - | - | 0.177 | 0.174 | 0.957 | 0.189 | 0.185 | 0.194 | 0.978 | 5.590 | 0.216 | 0.213 | 1.015 | 0.052 | ACCEPTED | 7 | P 21 21 21 vs reference P 21 21 2 |
| 5ebi | open | fail | C 2 2 21 | P 1 21 1 | 40.36 | 1.001 | 0.86 | 1.09 | +20.8% | 99.4 | 6.8 | 12.2% | 7.2% | 0.998 | 10.9 | - | - | 0.580 | 0.132 | 0.340 | 0.573 | 0.584 | 0.169 | 3.390 | -0.130 | 0.183 | 0.181 | 1.006 | 0.023 | REJECTED | 14 | C 2 2 21 vs reference P 1 21 1 |
| 5epe | open | pass | F 2 3 | F 2 3 | 0.03 | 0.999 | 1.75 | 1.90 | +7.7% | 99.7 | 13.8 | 26.0% | 6.5% | 0.997 | 11.1 | - | - | 0.179 | 0.117 | 0.969 | 0.183 | 0.186 | 0.167 | 1.093 | 9.540 | 0.210 | 0.200 | 1.052 | -0.103 | ACCEPTED | 21 |  |
| 5f6m | open | pass | P 21 21 21 | P 21 21 21 | 0.08 | 1.002 | 1.09 | 1.10 | +1.0% | 78.8 | 4.0 | 5.1% | 3.7% | 0.999 | 23.0 | - | - | 0.152 | 0.131 | 0.973 | 0.165 | 0.160 | 0.154 | 1.065 | 6.060 | 0.163 | 0.158 | 1.034 | -0.059 | ACCEPTED | 6 |  |
| 5j23 | open | pass | R 3:H | H 3 | 0.15 | 0.997 | 2.20 | 2.30 | +4.3% | 99.7 | 5.2 | 14.8% | 6.0% | 0.996 | 11.5 | - | - | 0.226 | 0.125 | 0.938 | 0.232 | 0.235 | 0.169 | 1.375 | 0.820 | 0.188 | 0.185 | 1.012 | 0.323 | ACCEPTED | 20 |  |
| 5jk4 | open | pass | P 1 21 1 | P 1 21 1 | 0.15 | 1.000 | 0.96 | 1.10 | +12.3% | 75.1 | 3.9 | 9.1% | 4.2% | 0.998 | 14.5 | - | - | 0.111 | 0.153 | 0.980 | 0.128 | 0.125 | 0.125 | 1.026 | 3.690 | 0.153 | 0.154 | 0.996 | 0.022 | ACCEPTED | 10 |  |
| 5jvn | open | pass | P 6 2 2 | P 6 2 2 | 0.03 | 0.999 | 2.23 | 2.90 | +22.9% | 98.6 | 16.8 | 16.5% | 5.4% | 0.998 | 14.9 | - | - | 0.228 | 0.125 | 0.919 | 0.246 | 0.246 | 0.235 | 1.047 | 1.390 | 0.249 | 0.242 | 1.029 | 0.086 | ACCEPTED | 21 |  |
| 5ky6 | open | unscored | P 1 2 1 | P 1 21 1 | 1.03 | 0.981 | 1.50 | 1.94 | +22.7% | 83.5 | 2.5 | 18.7% | 10.0% | 0.987 | 6.9 | - | - | 0.245 | 0.166 | 0.933 | 0.262 | 0.258 | 0.223 | 1.177 | 0.630 | 0.255 | 0.231 | 1.105 | -0.211 | ACCEPTED | 15 | P 1 2 1 vs reference P 1 21 1: the screw along b is undeterminable from these data (offered P 1 21 1) |
| 5lzl | open | pass | P 31 2 1 | P 31 2 1 | 0.37 | 0.990 | 2.89 | 3.47 | +16.8% | 95.6 | 9.0 | 18.5% | 5.0% | 0.997 | 14.6 | - | - | 0.222 | 0.140 | 0.877 | 0.229 | 0.234 | 0.250 | 0.917 | 1.280 | 0.265 | 0.257 | 1.031 | -0.038 | ACCEPTED | 9 |  |
| 5m17 | open | pass | I 4 | I 4 | 0.10 | 0.998 | 0.98 | 1.03 | +4.8% | 92.3 | 6.0 | 5.5% | 5.0% | 0.996 | 16.2 | - | - | 0.132 | 0.211 | 0.961 | 0.158 | 0.157 | 0.130 | 1.212 | 7.050 | 0.174 | 0.171 | 1.018 | -0.032 | ACCEPTED | 45 |  |
| 5mln | open | pass | P 21 21 2 | P 21 2 21 | 0.25 | 0.998 | 1.27 | 1.60 | +20.7% | 99.7 | 8.1 | 10.4% | 3.6% | 0.999 | 21.0 | - | - | 0.182 | 0.150 | 0.959 | 0.189 | 0.198 | 0.180 | 1.053 | 2.070 | 0.195 | 0.190 | 1.025 | -0.012 | ACCEPTED | 11 |  |
| 5nw5 | open | pass | P 21 21 21 | P 21 21 21 | 0.24 | 0.996 | 7.04 | 6.50 | -8.3% | 99.6 | 6.3 | 32.8% | 14.5% | 0.936 | 8.4 | - | - | 0.323 | 0.135 | 0.856 | 0.361 | 0.331 | 0.277 | 1.305 | 0.060 | 0.341 | 0.325 | 1.052 | 0.031 | ACCEPTED | 12 |  |
| 5ojv | open | pass | P 21 21 2 | P 21 21 2 | 0.50 | 0.993 | 1.85 | 2.06 | +10.2% | 98.6 | 6.5 | 14.5% | 4.8% | 0.982 | 12.7 | - | - | 0.174 | 0.150 | 0.959 | 0.186 | 0.191 | 0.194 | 0.962 | 1.500 | 0.215 | 0.214 | 1.006 | -0.002 | ACCEPTED | 24 |  |
| 5reo | open | pass | C 1 2 1 | C 1 2 1 | 0.36 | 1.010 | 1.65 | 1.88 | +12.4% | 99.4 | 3.0 | 23.1% | 7.9% | 0.989 | 23.3 | - | - | 0.204 | 0.055 | 0.960 | 0.200 | 0.208 | 0.227 | 0.884 | 0.750 | 0.232 | 0.233 | 0.996 | -0.034 | ACCEPTED | 6 |  |
| 5src | open | pass | P 41 | P 43 | 0.15 | 0.998 | 0.97 | 1.05 | +7.8% | 99.0 | 6.2 | 5.7% | 3.1% | 0.999 | 19.5 | - | - | 0.161 | 0.189 | 0.962 | 0.182 | 0.180 | 0.175 | 1.040 | 5.980 | 0.208 | 0.211 | 0.988 | 0.033 | ACCEPTED | 17 | P 41 vs reference P 43 (hand only (needs anomalous)); labelled P 43 from the model |
| 5t39 | open | pass | P 1 21 1 | P 1 21 1 | 0.17 | 1.004 | 1.00 | 1.10 | +8.9% | 89.9 | 4.2 | 7.3% | 4.4% | 0.998 | 16.1 | - | - | 0.151 | 0.079 | 0.956 | 0.156 | 0.154 | 0.154 | 1.016 | 6.350 | 0.183 | 0.182 | 1.006 | -0.054 | ACCEPTED | 19 |  |
| 5uth | open | pass | P 31 2 1 | P 31 2 1 | 0.23 | 0.994 | 1.72 | 1.95 | +11.7% | 82.8 | 8.4 | 10.2% | 6.9% | 0.998 | 10.8 | - | - | 0.179 | 0.145 | 0.959 | 0.194 | 0.188 | 0.202 | 0.959 | 3.950 | 0.215 | 0.220 | 0.979 | -0.000 | ACCEPTED | 5 |  |
| 5vml | open | pass | P 42 21 2 | P 42 21 2 | 0.05 | 0.999 | 1.53 | 1.70 | +10.2% | 83.9 | 8.1 | 10.0% | 8.1% | 0.998 | 10.5 | - | - | 0.154 | 0.177 | 0.969 | 0.170 | 0.162 | 0.171 | 0.997 | 5.530 | 0.175 | 0.179 | 0.973 | 0.009 | ACCEPTED | 5 |  |
| 6cdl | open | pass | P 21 21 2 | P 21 21 2 | 0.94 | 1.013 | 1.13 | 1.25 | +9.8% | 71.5 | 6.6 | 8.5% | 6.9% | 0.996 | 10.0 | - | - | 0.147 | 0.149 | 0.952 | 0.154 | 0.153 | 0.181 | 0.851 | 4.340 | 0.192 | 0.189 | 1.012 | -0.017 | ACCEPTED | 19 | deposited R_free from SHELXL-97: the R_free ratio is not like-for-like, read the REFMAC ratio |
| 6cee | open | pass | P 21 21 21 | P 21 21 21 | 0.05 | 1.002 | 1.38 | 1.55 | +10.8% | 87.8 | 6.1 | 5.1% | 3.4% | 0.999 | 26.1 | - | - | 0.166 | 0.117 | 0.954 | 0.173 | 0.181 | 0.169 | 1.021 | 9.730 | 0.182 | 0.182 | 0.999 | -0.001 | ACCEPTED | 7 |  |
| 6cs9 | open | pass | P 1 21 1 | P 1 21 1 | 0.07 | 0.999 | 1.71 | 1.85 | +7.8% | 90.1 | 3.8 | 10.1% | 4.3% | 0.998 | 12.9 | - | - | 0.212 | 0.146 | 0.903 | 0.206 | 0.227 | 0.227 | 0.908 | 0.790 | 0.258 | 0.252 | 1.023 | 0.009 | ACCEPTED | 9 |  |
| 6f3p | open | pass | C 1 2 1 | C 1 2 1 | 0.21 | 0.994 | 1.15 | 1.35 | +14.9% | 99.7 | 3.7 | 10.0% | 5.4% | 0.997 | 9.3 | - | - | 0.143 | 0.196 | 0.968 | 0.166 | 0.165 | 0.127 | 1.305 | -3.320 | 0.174 | 0.174 | 1.004 | 0.012 | ACCEPTED | 28 |  |
| 6fid | open | pass | P 21 21 21 | P 21 21 21 | 0.40 | 1.007 | 1.98 | 2.20 | +10.1% | 72.9 | 12.5 | 9.6% | 10.3% | 0.998 | 13.5 | - | - | 0.193 | 0.057 | 0.944 | 0.197 | 0.199 | 0.220 | 0.899 | 11.290 | 0.237 | 0.242 | 0.978 | -0.018 | ACCEPTED | 14 |  |
| 6fvz | open | pass | C 2 2 2 | C 2 2 2 | 0.18 | 0.996 | 1.48 | 1.80 | +17.7% | 99.4 | 6.7 | 24.5% | 5.1% | 0.996 | 20.8 | - | - | 0.198 | 0.090 | 0.955 | 0.202 | 0.206 | 0.199 | 1.019 | 1.330 | 0.205 | 0.207 | 0.992 | -0.005 | ACCEPTED | 23 |  |
| 6fwc | open | pass | C 2 2 2 | C 2 2 2 | 0.04 | 0.999 | 1.41 | 1.70 | +16.9% | 94.7 | 4.0 | 16.4% | 4.3% | 0.995 | 27.4 | - | - | 0.188 | 0.098 | 0.959 | 0.196 | 0.198 | 0.189 | 1.037 | 1.450 | 0.197 | 0.201 | 0.979 | 0.018 | ACCEPTED | 15 |  |
| 6g1f | open | pass | C 1 2 1 | C 1 2 1 | 0.06 | 0.999 | 1.98 | 2.25 | +12.1% | 99.6 | 3.8 | 11.2% | 3.8% | 0.997 | 20.8 | - | - | 0.206 | 0.112 | 0.953 | 0.219 | 0.217 | 0.211 | 1.038 | 1.040 | 0.231 | 0.226 | 1.018 | 0.012 | ACCEPTED | 18 |  |
| 6gvk | open | pass | C 1 2 1 | C 1 2 1 | 0.13 | 0.997 | 1.42 | 1.55 | +8.5% | 99.6 | 6.7 | 5.3% | 3.3% | 0.999 | 19.6 | - | - | 0.201 | 0.182 | 0.952 | 0.215 | 0.213 | 0.210 | 1.025 | 2.030 | 0.225 | 0.227 | 0.991 | -0.007 | ACCEPTED | 13 |  |
| 6h2p_1p89A | open | pass | C 2 2 21 | C 2 2 21 | 0.08 | 0.998 | 1.76 | - | - | 87.8 | 10.2 | 8.7% | 5.3% | 0.999 | 22.6 | - | - | 0.144 | 0.073 | 0.971 | 0.149 | 0.148 | 0.170 | 0.876 | 9.050 | 0.171 | 0.159 | 1.072 | 0.026 | ACCEPTED | 20 |  |
| 6h2p_native | open | pass | C 2 2 21 | C 2 2 21 | 0.06 | 0.999 | 1.32 | 1.48 | +10.8% | 99.5 | 6.6 | 13.6% | 4.0% | 0.999 | 19.8 | - | - | 0.160 | 0.070 | 0.973 | 0.165 | 0.165 | 0.170 | 0.968 | 3.330 | 0.175 | 0.182 | 0.958 | 0.042 | ACCEPTED | 25 |  |
| 6h5t | open | pass | I 4 2 2 | I 4 2 2 | 0.40 | 0.991 | 1.45 | 1.69 | +13.9% | 99.1 | 7.3 | 14.7% | 8.3% | 0.996 | 9.3 | - | - | 0.197 | 0.209 | 0.945 | 0.225 | 0.221 | 0.191 | 1.179 | 9.050 | 0.226 | 0.214 | 1.056 | -0.014 | ACCEPTED | 13 |  |
| 6hv2 | open | pass | P 61 2 2 | P 61 2 2 | 0.06 | 0.999 | 1.40 | 1.71 | +18.0% | 99.7 | 28.9 | 19.8% | 5.4% | 1.000 | 14.6 | - | - | 0.219 | 0.262 | 0.958 | 0.239 | 0.241 | 0.263 | 0.908 | 7.840 | 0.270 | 0.326 | 0.826 | -0.004 | ACCEPTED | 18 |  |
| 6hwj | open | pass | P 1 21 1 | P 1 21 1 | 0.10 | 1.001 | 1.70 | 1.98 | +13.9% | 97.5 | 3.5 | 9.3% | 2.5% | 0.999 | 38.5 | - | - | 0.189 | 0.102 | 0.960 | 0.190 | 0.196 | 0.214 | 0.887 | 1.500 | 0.215 | 0.223 | 0.967 | 0.052 | ACCEPTED | 8 |  |
| 6i3j | open | pass | F 2 2 2 | F 2 2 2 | 0.17 | 1.000 | 2.33 | 2.59 | +10.1% | 98.9 | 7.2 | 21.5% | 12.7% | 0.985 | 7.8 | - | - | 0.192 | 0.179 | 0.935 | 0.229 | 0.228 | 0.226 | 1.016 | 2.080 | 0.215 | 0.190 | 1.133 | -0.005 | ACCEPTED | 16 |  |
| 6iu5 | open | pass | P 31 | P 31 | 0.02 | 1.000 | 2.12 | 2.25 | +5.9% | 99.2 | 4.8 | 18.2% | 11.2% | 0.993 | 8.0 | - | - | 0.212 | 0.079 | 0.933 | 0.215 | 0.221 | 0.250 | 0.862 | 7.660 | 0.260 | 0.258 | 1.007 | -0.018 | ACCEPTED | 11 |  |
| 6iu6 | open | pass | P 31 | P 31 | 0.33 | 0.996 | 2.37 | 2.90 | +18.1% | 97.9 | 4.2 | 12.1% | 8.5% | 0.995 | 6.6 | - | - | 0.221 | 0.166 | 0.950 | 0.232 | 0.238 | 0.211 | 1.099 | 3.380 | 0.224 | 0.209 | 1.067 | -0.026 | ACCEPTED | 10 |  |
| 6iu8 | open | pass | P 31 | P 31 | 0.09 | 0.998 | 2.34 | 2.70 | +13.4% | 99.7 | 10.2 | 14.2% | 7.5% | 0.997 | 8.0 | - | - | 0.270 | 0.149 | 0.908 | 0.281 | 0.280 | 0.215 | 1.310 | 1.210 | 0.211 | 0.215 | 0.981 | -0.028 | ACCEPTED | 8 |  |
| 6iu9 | open | pass | P 31 | P 31 | 0.20 | 1.002 | 2.76 | 3.00 | +7.9% | 99.7 | 4.8 | 13.9% | 9.7% | 0.994 | 5.5 | - | - | 0.313 | 0.106 | 0.831 | 0.323 | 0.315 | 0.265 | 1.218 | 1.470 | 0.257 | 0.254 | 1.011 | -0.023 | ACCEPTED | 11 |  |
| 6jgh | open | pass | P 21 21 21 | P 21 21 21 | 0.34 | 1.008 | 0.88 | 0.94 | +6.3% | 99.3 | 7.3 | 23.0% | 10.7% | 0.990 | 6.7 | - | - | 0.134 | 0.155 | 0.967 | 0.153 | 0.154 | 0.129 | 1.184 | 2.050 | 0.173 | 0.163 | 1.066 | -0.067 | ACCEPTED | 25 | deposited R_free from SHELXL: the R_free ratio is not like-for-like, read the REFMAC ratio |
| 6jgi | open | pass | P 21 21 21 | P 21 21 21 | 0.20 | 0.997 | 0.75 | 0.85 | +11.9% | 98.5 | 7.0 | 14.3% | 8.5% | 0.995 | 8.4 | - | - | 0.112 | 0.147 | 0.975 | 0.128 | 0.127 | 0.112 | 1.148 | 6.300 | 0.145 | 0.147 | 0.987 | 0.068 | ACCEPTED | 26 |  |
| 6jgj | open | pass | P 21 21 21 | P 21 21 21 | 0.37 | 0.992 | 0.65 | 0.78 | +17.2% | 84.5 | 7.0 | 8.2% | 5.5% | 0.999 | 11.5 | - | - | 0.153 | 0.076 | 0.968 | 0.157 | 0.157 | 0.125 | 1.257 | 2.370 | 0.184 | 0.165 | 1.116 | 0.063 | ACCEPTED | 26 | deposited R_free from SHELXL: the R_free ratio is not like-for-like, read the REFMAC ratio |
| 6moj | open | pass | I 41 2 2 | I 41 2 2 | 0.14 | 0.997 | 2.43 | 2.43 | +0.0% | 99.7 | 26.2 | 51.5% | 8.8% | 0.998 | 8.4 | - | - | 0.249 | 0.196 | 0.925 | 0.258 | 0.262 | 0.250 | 1.028 | 1.160 | 0.276 | 0.282 | 0.977 | 0.026 | ACCEPTED | 30 |  |
| 6nen | open | pass | P 3 1 2 | P 3 1 2 | 0.17 | 0.998 | 1.77 | 2.15 | +17.8% | 99.6 | 22.0 | 26.2% | 10.4% | 0.997 | 6.1 | - | - | 0.208 | 0.116 | 0.939 | 0.217 | 0.215 | 0.208 | 1.046 | 0.260 | 0.212 | 0.210 | 1.007 | 0.003 | ACCEPTED | 13 |  |
| 6o2h | open | pass | P 1 | P 1 | 0.74 | 0.982 | 1.10 | 1.21 | +9.5% | 30.3 | 1.1 | 6.4% | 7.8% | 0.979 | 31.0 | - | - | 0.098 | 0.132 | 0.932 | 0.133 | 0.129 | 0.117 | 1.133 | 0.120 | 0.179 | 0.170 | 1.052 | -0.007 | ACCEPTED | 7 |  |
| 6oel | open | pass | F 41 3 2 | F 41 3 2 | 0.09 | 0.997 | 2.85 | 3.10 | +8.2% | 99.7 | 40.2 | 36.1% | 8.0% | 0.998 | 10.3 | - | - | 0.248 | 0.133 | 0.820 | 0.255 | 0.258 | 0.256 | 0.999 | 0.610 | 0.278 | 0.285 | 0.976 | -0.031 | ACCEPTED | 21 |  |
| 6oww | open | pass | P 41 21 2 | P 1 21 1 | 0.24 | 0.997 | 2.83 | 3.84 | +26.3% | 99.7 | 41.4 | 177.6% | 13.4% | 0.995 | 12.4 | - | - | 0.355 | 0.060 | 0.890 | 0.365 | 0.358 | 0.340 | 1.074 | 2.060 | 0.326 | 0.340 | 0.959 | -0.043 | ACCEPTED | 21 | P 41 21 2 vs reference P 1 21 1: accepted alternative P 41 21 2 - a knife-edge this battery does not decide |
| 6p8j | open | pass | P 1 21 1 | P 1 21 1 | 0.38 | 0.993 | 1.35 | 1.47 | +8.2% | 98.3 | 3.1 | 16.1% | 6.0% | 0.992 | 9.2 | - | - | 0.208 | 0.084 | 0.941 | 0.214 | 0.214 | 0.229 | 0.935 | 0.260 | 0.230 | 0.242 | 0.949 | 0.056 | ACCEPTED | 38 |  |
| 6p8p | open | pass | P 4 | P 4 | 0.12 | 1.003 | 1.45 | 1.64 | +11.5% | 99.7 | 6.7 | 13.6% | 5.0% | 0.998 | 16.0 | - | - | 0.191 | 0.112 | 0.951 | 0.203 | 0.202 | 0.198 | 1.024 | 1.890 | 0.210 | 0.203 | 1.035 | -0.013 | ACCEPTED | 12 |  |
| 6pb3 | open | pass | P 6 | P 6 | 0.11 | 1.003 | 1.84 | 2.05 | +10.1% | 93.5 | 10.3 | 6.6% | 3.0% | 1.000 | 24.8 | - | - | 0.214 | 0.102 | 0.951 | 0.227 | 0.218 | 0.252 | 0.903 | 10.510 | 0.269 | 0.271 | 0.995 | 0.046 | ACCEPTED | 17 |  |
| 6pxb | open | pass | P 31 1 2 | P 32 | 0.27 | 0.994 | 1.41 | 1.75 | +19.5% | 99.7 | 10.0 | 8.7% | 4.7% | 0.999 | 12.1 | - | - | 0.239 | 0.242 | 0.959 | 0.277 | 0.259 | 0.263 | 1.051 | 0.660 | 0.291 | 0.294 | 0.991 | -0.001 | ACCEPTED | 11 | P 31 1 2 vs reference P 32: accepted alternative P 32 1 2 - a knife-edge this battery does not decide |
| 6pxc | open | pass | I 2 2 2 | I 2 2 2 | 0.24 | 0.995 | 1.43 | 1.60 | +10.9% | 96.8 | 5.7 | 7.7% | 5.3% | 0.998 | 10.5 | - | - | 0.209 | 0.168 | 0.963 | 0.214 | 0.217 | 0.210 | 1.022 | 0.650 | 0.227 | 0.222 | 1.022 | 0.028 | ACCEPTED | 8 |  |
| 6qaj | open | pass | C 2 2 21 | C 2 2 21 | 0.47 | 0.991 | 2.78 | 2.90 | +4.2% | 99.7 | 9.2 | 24.5% | 4.8% | 0.999 | 12.8 | - | - | 0.320 | 0.193 | 0.864 | 0.332 | 0.328 | 0.291 | 1.139 | 4.320 | 0.310 | 0.325 | 0.954 | -0.064 | ACCEPTED | 13 |  |
| 6r72 | open | pass | P 1 21 1 | P 1 21 1 | 1.47 | 0.978 | 4.39 | 3.95 | -11.1% | 99.7 | 7.1 | 16.6% | 3.6% | 1.000 | 16.6 | - | - | 0.365 | 0.045 | 0.589 | 0.370 | 0.367 | 0.321 | 1.153 | 0.120 | 0.393 | 0.380 | 1.035 | -0.232 | ACCEPTED | 16 |  |
| 6rlr | open | pass | P 1 | P 1 | 0.08 | 0.999 | 1.94 | 2.00 | +3.0% | 97.7 | 3.5 | 12.1% | 4.0% | 0.998 | 16.3 | - | - | 0.249 | 0.077 | 0.896 | 0.255 | 0.254 | 0.279 | 0.912 | 0.690 | 0.286 | 0.281 | 1.020 | -0.034 | ACCEPTED | 10 |  |
| 6rym | open | pass | P 41 | P 43 | 0.06 | 0.998 | 1.45 | 1.46 | +0.5% | 79.7 | 3.9 | 4.2% | 4.1% | 0.998 | 22.8 | - | - | 0.170 | 0.246 | 0.940 | 0.190 | 0.183 | 0.184 | 1.033 | 14.330 | 0.198 | 0.194 | 1.023 | -0.009 | ACCEPTED | 10 | P 41 vs reference P 43 (hand only (needs anomalous)); labelled P 43 from the model |
| 6s1u | open | pass | P 1 21 1 | P 1 21 1 | 0.13 | 1.002 | 1.76 | 1.90 | +7.4% | 95.3 | 3.8 | 22.2% | 5.7% | 0.991 | 13.4 | - | - | 0.201 | 0.108 | 0.950 | 0.200 | 0.210 | 0.235 | 0.848 | 0.580 | 0.244 | 0.251 | 0.972 | -0.005 | ACCEPTED | 11 |  |
| 6toc | open | pass | P 42 2 2 | P 42 | 0.34 | 0.990 | 1.65 | 1.85 | +11.2% | 99.7 | 24.3 | 9.8% | 2.3% | 1.000 | 25.1 | - | - | 0.277 | 0.169 | 0.973 | 0.272 | 0.283 | 0.265 | 1.028 | 0.540 | 0.245 | 0.247 | 0.993 | 0.136 | ACCEPTED | 7 | P 42 2 2 vs reference P 42: accepted alternative P 42 2 2 - a knife-edge this battery does not decide |
| 6ttn | open | pass | P 21 21 21 | P 21 21 21 | 0.13 | 1.000 | 1.05 | 1.12 | +6.2% | 96.4 | 11.3 | 10.4% | 4.6% | 0.999 | 14.5 | - | - | 0.134 | 0.089 | 0.975 | 0.143 | 0.140 | 0.146 | 0.982 | 8.310 | 0.169 | 0.172 | 0.984 | 0.092 | ACCEPTED | 26 |  |
| 6u7g | open | pass | P 1 21 1 | P 1 21 1 | 0.09 | 1.002 | 1.89 | 2.35 | +19.7% | 79.3 | 3.3 | 7.7% | 4.1% | 0.998 | 13.5 | - | - | 0.197 | 0.102 | 0.920 | 0.200 | 0.203 | 0.218 | 0.916 | 1.590 | 0.231 | 0.237 | 0.974 | -0.102 | ACCEPTED | 13 |  |
| 6ukf | open | pass | P 1 21 1 | P 1 21 1 | 0.07 | 1.000 | 0.95 | 1.00 | +5.3% | 90.3 | 7.1 | 9.8% | 5.8% | 0.998 | 9.9 | - | - | 0.164 | 0.016 | 0.959 | 0.159 | 0.165 | 0.166 | 0.957 | 2.380 | 0.182 | 0.191 | 0.952 | 0.037 | ACCEPTED | 24 |  |
| 6v2r | open | pass | P 41 21 2 | P 41 21 2 | 0.03 | 1.000 | 1.38 | 1.60 | +13.6% | 92.5 | 11.3 | 4.9% | 2.8% | 1.000 | 26.4 | - | - | 0.204 | 0.231 | 0.948 | 0.212 | 0.232 | 0.235 | 0.899 | 12.920 | 0.262 | 0.263 | 0.995 | 0.012 | ACCEPTED | 7 |  |
| 6vww | open | pass | P 63 | P 63 | 0.20 | 1.005 | 1.99 | 2.20 | +9.7% | 99.7 | 5.6 | 16.4% | 8.9% | 0.993 | 8.0 | - | - | 0.240 | 0.118 | 0.926 | 0.243 | 0.249 | 0.178 | 1.370 | 0.680 | 0.256 | 0.249 | 1.025 | 0.004 | ACCEPTED | 11 |  |
| 6w4h | open | pass | P 31 2 1 | P 31 2 1 | 0.02 | 1.000 | 1.62 | 1.80 | +10.2% | 97.5 | 6.9 | 7.6% | 3.9% | 0.999 | 18.5 | - | - | 0.163 | 0.168 | 0.966 | 0.169 | 0.176 | 0.163 | 1.041 | 4.710 | 0.195 | 0.196 | 0.995 | -0.012 | ACCEPTED | 19 |  |
| 6w75 | open | pass | P 31 2 1 | P 32 2 1 | 0.02 | 1.000 | 1.69 | 1.95 | +13.6% | 99.7 | 10.5 | 11.9% | 4.7% | 0.999 | 15.9 | - | - | 0.175 | 0.169 | 0.961 | 0.187 | 0.187 | 0.174 | 1.073 | 3.650 | 0.192 | 0.194 | 0.991 | -0.017 | ACCEPTED | 21 | P 31 2 1 vs reference P 32 2 1 (hand only (needs anomalous)); labelled P 32 2 1 from the model |
| 6wzo | open | pass | P 1 | P 1 | 0.05 | 0.999 | 1.04 | 1.42 | +26.4% | 68.3 | 3.8 | 6.1% | 3.6% | 0.999 | 16.9 | - | - | 0.174 | 0.123 | 0.958 | 0.175 | 0.176 | 0.173 | 1.011 | 2.780 | 0.177 | 0.184 | 0.961 | -0.007 | ACCEPTED | 25 |  |
| 6yqf | open | pass | P 21 21 2 | P 21 21 2 | 0.67 | 1.018 | 3.15 | 3.33 | +5.3% | 99.4 | 5.0 | 57.0% | 11.6% | 0.994 | 5.3 | - | - | 0.455 | 0.190 | 0.881 | 0.505 | 0.468 | 0.367 | 1.375 | 0.410 | 0.410 | 0.415 | 0.989 | -0.235 | ACCEPTED | 33 |  |
| 6z8o | open | pass | P 1 21 1 | P 1 21 1 | 0.61 | 1.016 | 2.16 | 2.20 | +1.8% | 88.1 | 3.6 | 19.0% | 5.4% | 0.995 | 14.5 | - | - | 0.284 | 0.063 | 0.898 | 0.289 | 0.287 | 0.275 | 1.054 | 1.200 | 0.302 | 0.286 | 1.056 | -0.055 | ACCEPTED | 12 |  |
| 6z9g | open | pass | P 1 21 1 | P 1 21 1 | 0.25 | 1.002 | 1.62 | 1.76 | +8.1% | 83.6 | 4.3 | 15.9% | 5.9% | 0.995 | 10.7 | - | - | 0.217 | 0.093 | 0.961 | 0.219 | 0.220 | 0.240 | 0.912 | 2.390 | 0.249 | 0.248 | 1.002 | -0.078 | ACCEPTED | 38 |  |
| 6ze4 | open | pass | P 21 21 21 | P 21 21 21 | 0.49 | 0.990 | 1.29 | 1.60 | +19.2% | 96.1 | 8.0 | 19.9% | 5.7% | 0.981 | 10.9 | - | - | 0.219 | 0.063 | 0.961 | 0.223 | 0.221 | 0.202 | 1.105 | 1.700 | 0.201 | 0.185 | 1.088 | -0.107 | ACCEPTED | 28 |  |
| 6zqr | open | pass | P 4 | P 4 | 0.33 | 1.008 | 1.77 | 1.93 | +8.4% | 99.7 | 8.2 | 20.0% | 8.3% | 0.995 | 8.9 | - | - | 0.197 | 0.155 | 0.950 | 0.202 | 0.210 | 0.191 | 1.055 | 1.420 | 0.213 | 0.202 | 1.058 | -0.099 | ACCEPTED | 13 |  |
| 6zqy | open | pass | P 4 | P 4 | 0.12 | 0.997 | 1.69 | 1.85 | +8.9% | 98.5 | 7.8 | 22.0% | 5.5% | 0.994 | 13.0 | - | - | 0.209 | 0.146 | 0.950 | 0.217 | 0.222 | 0.196 | 1.105 | 1.440 | 0.215 | 0.205 | 1.047 | -0.087 | ACCEPTED | 24 |  |
| 6zr0 | open | pass | P 4 | P 4 | 0.07 | 1.001 | 1.64 | 1.94 | +15.3% | 97.6 | 3.7 | 12.9% | 4.0% | 0.993 | 25.2 | - | - | 0.215 | 0.073 | 0.956 | 0.218 | 0.218 | 0.210 | 1.037 | 1.820 | 0.221 | 0.219 | 1.011 | 0.011 | ACCEPTED | 14 |  |
| 7arr | open | pass | P 1 | P 1 | 0.14 | 1.003 | 0.92 | 1.10 | +16.6% | 69.9 | 3.5 | 3.7% | 3.0% | 0.999 | 18.6 | - | - | 0.155 | 0.167 | 0.965 | 0.162 | 0.160 | 0.161 | 1.006 | -0.510 | 0.203 | 0.198 | 1.022 | -0.073 | ACCEPTED | 16 |  |
| 7atg | open | pass | P 21 21 21 | P 21 21 21 | 0.02 | 1.000 | 0.60 | 0.60 | +0.3% | 86.7 | 3.8 | 5.1% | 7.2% | 0.994 | 23.1 | - | - | 0.125 | 0.134 | 0.548 | 0.160 | 0.159 | 0.095 | 1.687 | 6.770 | 0.173 | 0.159 | 1.090 | -0.005 | ACCEPTED | 19 | deposited R_free from SHELXL: the R_free ratio is not like-for-like, read the REFMAC ratio |
| 7bgt | open | pass | P 1 | P 1 | 0.36 | 0.990 | 1.79 | 1.93 | +7.0% | 98.0 | 2.2 | 13.6% | 5.7% | 0.993 | 17.0 | - | - | 0.195 | 0.121 | 0.955 | 0.207 | 0.206 | 0.212 | 0.979 | 0.220 | 0.228 | 0.226 | 1.010 | -0.007 | ACCEPTED | 10 |  |
| 7bgu | open | pass | P 1 | P 1 | 0.12 | 0.997 | 2.38 | 2.43 | +2.3% | 97.2 | 2.5 | 10.3% | 4.6% | 0.985 | 18.6 | - | - | 0.218 | 0.095 | 0.934 | 0.225 | 0.231 | 0.236 | 0.953 | -0.350 | 0.241 | 0.235 | 1.026 | -0.136 | ACCEPTED | 7 |  |
| 7brr | open | pass | P 1 21 1 | P 1 21 1 | 0.13 | 0.998 | 1.24 | 1.35 | +7.9% | 96.7 | 6.3 | 6.7% | 3.8% | 0.999 | 16.4 | - | - | 0.192 | 0.088 | 0.962 | 0.190 | 0.195 | 0.197 | 0.965 | 3.090 | 0.205 | 0.209 | 0.981 | -0.044 | ACCEPTED | 13 |  |
| 7d98 | open | pass | P 61 2 2 | P 61 2 2 | 0.16 | 1.002 | 3.31 | 3.60 | +8.2% | 97.5 | 13.8 | 30.9% | 5.2% | 0.997 | 15.5 | - | - | 0.284 | 0.057 | 0.794 | 0.311 | 0.287 | 0.286 | 1.086 | 0.690 | 0.293 | 0.296 | 0.990 | 0.006 | ACCEPTED | 7 |  |
| 7dkp | open | pass | P 1 21 1 | P 1 21 1 | 0.17 | 1.004 | 1.18 | 1.45 | +18.3% | 66.2 | 7.4 | 12.1% | 4.6% | 0.998 | 26.4 | - | - | 0.159 | 0.116 | 0.969 | 0.162 | 0.165 | 0.160 | 1.011 | 2.770 | 0.170 | 0.172 | 0.987 | 0.014 | ACCEPTED | 18 |  |
| 7k1l | open | unscored | P 6 | P 63 | 0.28 | 0.995 | 1.91 | 2.25 | +15.2% | 98.9 | 6.5 | 16.2% | 8.3% | 0.994 | 9.9 | - | - | 0.260 | 0.100 | 0.909 | 0.268 | 0.268 | 0.192 | 1.401 | 0.800 | 0.271 | 0.266 | 1.017 | 0.094 | ACCEPTED | 13 | P 6 vs reference P 63: the screw along c is undeterminable from these data (offered P 61 / P 65 / P 62 / P 64 / P 63) |
| 7kcn | open | pass | P 41 2 2 | P 41 2 2 | 0.04 | 1.001 | 1.39 | 1.46 | +4.7% | 92.8 | 20.7 | 7.8% | 7.6% | 0.999 | 11.9 | - | - | 0.172 | 0.152 | 0.964 | 0.186 | 0.189 | 0.182 | 1.025 | 8.210 | 0.209 | 0.198 | 1.058 | -0.012 | ACCEPTED | 17 |  |
| 7l6j | open | pass | I 41 3 2 | I 41 3 2 | 0.00 | 1.000 | 1.50 | 1.78 | +15.5% | 99.7 | 29.0 | 21.0% | 7.5% | 0.999 | 10.5 | - | - | 0.172 | 0.184 | 0.967 | 0.188 | 0.189 | 0.154 | 1.215 | 29.150 | 0.180 | 0.178 | 1.012 | -0.001 | ACCEPTED | 28 |  |
| 7l84 | open | pass | P 41 21 2 | P 43 21 2 | 0.04 | 1.000 | 1.70 | 1.70 | +0.0% | 91.6 | 33.5 | 9.1% | 13.0% | 0.999 | 11.3 | - | - | 0.150 | 0.091 | 0.917 | 0.169 | 0.164 | 0.162 | 1.042 | 17.540 | 0.179 | 0.183 | 0.977 | -0.007 | ACCEPTED | 10 | P 41 21 2 vs reference P 43 21 2 (hand only (needs anomalous)); labelled P 43 21 2 from the model |
| 7mzt | open | unscored | P 21 21 21 | P 21 21 2 | 0.63 | 0.997 | 3.21 | 4.07 | +21.1% | 99.6 | 9.8 | 365.4% | 34.6% | 0.983 | 3.9 | - | - | 0.412 | 0.116 | 0.547 | 0.420 | 0.418 | 0.372 | 1.126 | -0.130 | 0.394 | 0.398 | 0.990 | -0.020 | ACCEPTED | 22 | P 21 21 21 vs reference P 21 21 2: the screw along c is undeterminable from these data (offered P 21 21 2) |
| 7n0i | open | pass | P 21 21 21 | P 21 21 21 | 0.28 | 0.993 | 1.64 | 2.20 | +25.7% | 99.7 | 6.6 | 13.7% | 5.6% | 0.998 | 10.5 | - | - | 0.266 | 0.227 | 0.920 | 0.288 | 0.288 | 0.271 | 1.060 | 0.620 | 0.292 | 0.282 | 1.034 | 0.061 | ACCEPTED | 16 |  |
| 7n2s | open | pass | P 1 21 1 | P 1 21 1 | 0.04 | 0.999 | 2.56 | 2.37 | -8.1% | 97.6 | 3.4 | 58.7% | 7.1% | 0.927 | 14.8 | - | - | 0.301 | 0.123 | 0.820 | 0.316 | 0.312 | 0.311 | 1.015 | 0.110 | 0.329 | 0.325 | 1.014 | -0.024 | ACCEPTED | 8 |  |
| 7orr | open | pass | I 2 3 | I 21 3 | 0.06 | 0.998 | 1.64 | 1.79 | +8.7% | 99.7 | 15.9 | 7.1% | 4.1% | 1.000 | 25.4 | - | - | 0.183 | 0.153 | 0.964 | 0.198 | 0.195 | 0.184 | 1.073 | 5.080 | 0.187 | 0.181 | 1.033 | 0.053 | ACCEPTED | 14 | I 2 3 vs reference I 21 3 (UNDECIDABLE from intensities) |
| 7os3 | open | pass | P 21 21 21 | P 21 21 21 | 0.17 | 1.004 | 1.96 | 2.18 | +10.2% | 83.6 | 11.4 | 8.9% | 3.8% | 0.999 | 23.9 | - | - | 0.182 | 0.134 | 0.960 | 0.192 | 0.193 | 0.224 | 0.860 | 5.730 | 0.233 | 0.237 | 0.984 | -0.006 | ACCEPTED | 16 |  |
| 7ou1 | open | pass | P 1 21 1 | P 1 21 1 | 0.05 | 1.000 | 1.39 | 1.65 | +15.6% | 86.7 | 3.3 | 15.7% | 7.7% | 0.991 | 9.0 | - | - | 0.202 | 0.105 | 0.956 | 0.209 | 0.210 | 0.222 | 0.945 | 1.470 | 0.228 | 0.237 | 0.961 | 0.085 | ACCEPTED | 14 |  |
| 7ph1 | open | pass | I 2 2 2 | I 2 2 2 | 0.12 | 0.998 | 1.09 | 1.18 | +7.6% | 99.7 | 7.1 | 11.2% | 5.4% | 0.998 | 16.1 | - | - | 0.155 | 0.163 | 0.968 | 0.175 | 0.173 | 0.166 | 1.056 | 3.230 | 0.208 | 0.208 | 0.997 | 0.042 | ACCEPTED | 39 |  |
| 7pq7 | open | pass | C 1 2 1 | C 1 2 1 | 0.30 | 0.992 | 1.39 | 1.55 | +10.6% | 98.6 | 3.7 | 6.6% | 4.4% | 0.998 | 13.6 | - | - | 0.188 | 0.194 | 0.946 | 0.215 | 0.210 | 0.200 | 1.072 | 2.270 | 0.230 | 0.229 | 1.004 | 0.009 | ACCEPTED | 8 |  |
| 7q6j | open | pass | P 21 21 21 | P 21 21 21 | 0.40 | 0.995 | 2.00 | 2.20 | +8.9% | 99.7 | 7.3 | 14.5% | 5.4% | 0.998 | 10.0 | - | - | 0.224 | 0.123 | 0.945 | 0.234 | 0.238 | 0.236 | 0.991 | 1.400 | 0.258 | 0.259 | 0.994 | -0.010 | ACCEPTED | 16 |  |
| 7qij | open | pass | P 21 21 21 | P 21 21 21 | 0.42 | 0.991 | 3.62 | 4.10 | +11.8% | 99.7 | 6.8 | 24.5% | 5.8% | 0.996 | 9.2 | - | - | 0.349 | 0.116 | 0.857 | 0.360 | 0.358 | 0.325 | 1.109 | 0.170 | 0.363 | 0.364 | 0.998 | 0.066 | ACCEPTED | 43 |  |
| 7qis | open | pass | P 61 | P 61 | 0.06 | 0.999 | 1.76 | 1.83 | +4.0% | 99.6 | 9.2 | 21.2% | 6.3% | 0.997 | 17.2 | - | - | 0.166 | 0.199 | 0.963 | 0.193 | 0.192 | 0.189 | 1.024 | 1.410 | 0.215 | 0.208 | 1.031 | 0.056 | ACCEPTED | 17 |  |
| 7raa | open | pass | P 41 21 2 | P 43 21 2 | 0.10 | 0.997 | 2.64 | 2.69 | +1.9% | 99.2 | 35.8 | 17.7% | 5.7% | 1.000 | 10.4 | - | - | 0.297 | 0.188 | 0.919 | 0.335 | 0.304 | 0.294 | 1.139 | 0.500 | 0.306 | 0.308 | 0.994 | -0.037 | ACCEPTED | 12 | P 41 21 2 vs reference P 43 21 2 (hand only (needs anomalous)); labelled P 43 21 2 from the model |
| 7ris | open | pass | P 31 2 1 | P 32 2 1 | 0.07 | 1.000 | 1.51 | 1.72 | +12.2% | 96.1 | 17.9 | 10.1% | 3.3% | 1.000 | 30.9 | - | - | 0.189 | 0.039 | 0.967 | 0.189 | 0.190 | 0.201 | 0.940 | 2.190 | 0.206 | 0.209 | 0.987 | 0.006 | ACCEPTED | 16 | P 31 2 1 vs reference P 32 2 1 (hand only (needs anomalous)); labelled P 32 2 1 from the model |
| 7rji | open | pass | R 3 2:H | H 3 2 | 0.12 | 1.003 | 1.47 | 1.71 | +14.2% | 99.3 | 28.2 | 15.6% | 8.9% | 0.999 | 7.9 | - | - | 0.208 | 0.084 | 0.945 | 0.197 | 0.211 | 0.224 | 0.877 | 6.800 | 0.225 | 0.232 | 0.970 | 0.084 | ACCEPTED | 15 |  |
| 7t5t | open | pass | P 42 21 2 | P 42 21 2 | 0.06 | 0.999 | 1.24 | 1.35 | +8.1% | 98.5 | 12.6 | 6.5% | 4.4% | 0.999 | 16.5 | - | - | 0.163 | 0.249 | 0.964 | 0.193 | 0.189 | 0.168 | 1.147 | 11.250 | 0.193 | 0.189 | 1.019 | 0.024 | ACCEPTED | 14 |  |
| 7tcd | open | pass | C 1 2 1 | C 1 2 1 | 0.26 | 1.004 | 1.67 | 1.70 | +1.9% | 70.7 | 7.2 | 8.8% | 4.3% | 0.999 | 18.0 | - | - | 0.191 | 0.212 | 0.957 | 0.212 | 0.207 | 0.252 | 0.840 | 1.130 | 0.248 | 0.256 | 0.971 | -0.056 | ACCEPTED | 17 |  |
| 7yzx | open | pass | P 63 2 2 | P 63 2 2 | 0.24 | 0.994 | 1.87 | 1.90 | +1.6% | 99.7 | 14.2 | 20.4% | 6.1% | 0.998 | 10.5 | - | - | 0.211 | 0.109 | 0.954 | 0.214 | 0.215 | 0.229 | 0.935 | 1.410 | 0.235 | 0.230 | 1.023 | 0.021 | ACCEPTED | 23 |  |
| 8a1a | open | pass | P 61 | P 65 | 0.26 | 0.992 | 1.91 | 2.05 | +7.0% | 99.7 | 42.5 | 52.5% | 8.2% | 0.998 | 19.2 | - | - | 0.177 | 0.030 | 0.962 | 0.179 | 0.178 | 0.185 | 0.967 | 1.790 | 0.176 | 0.179 | 0.982 | -0.005 | ACCEPTED | 48 | P 61 vs reference P 65 (hand only (needs anomalous)); labelled P 65 from the model |
| 8agq | open | pass | C 1 2 1 | C 1 2 1 | 0.07 | 0.999 | 0.95 | 1.09 | +13.4% | 91.5 | 5.8 | 9.2% | 3.8% | 0.999 | 14.6 | - | - | 0.135 | 0.180 | 0.972 | 0.159 | 0.155 | 0.149 | 1.067 | 5.970 | 0.167 | 0.174 | 0.963 | 0.060 | ACCEPTED | 20 |  |
| 8c3e | open | unscored | P 3 2 1 | P 31 2 1 | 0.24 | 0.994 | 1.68 | 2.10 | +20.0% | 93.2 | 3.4 | 28.8% | 10.6% | 0.966 | 5.7 | - | - | 0.357 | 0.081 | 0.769 | 0.365 | 0.361 | 0.249 | 1.468 | 1.180 | 0.370 | 0.365 | 1.012 | -0.079 | ACCEPTED | 2 | P 3 2 1 vs reference P 31 2 1: the screw along c is undeterminable from these data (offered P 31 2 1 / P 32 2 1) |
| 8dqb | open | pass | I 2 3 | I 2 3 | 0.08 | 0.998 | 2.04 | 2.50 | +18.3% | 97.3 | 10.2 | 14.3% | 4.4% | 0.996 | 22.1 | - | - | 0.230 | 0.113 | 0.942 | 0.237 | 0.243 | 0.239 | 0.991 | 3.070 | 0.254 | 0.253 | 1.004 | 0.006 | ACCEPTED | 9 |  |
| 8dyz | open | pass | P 41 21 2 | P 43 21 2 | 0.08 | 0.999 | 1.14 | 1.27 | +10.4% | 64.2 | 3.8 | 3.1% | 2.4% | 0.999 | 37.8 | - | - | 0.120 | 0.047 | 0.973 | 0.121 | 0.122 | 0.133 | 0.907 | 4.220 | 0.171 | 0.174 | 0.985 | -0.050 | ACCEPTED | 7 | P 41 21 2 vs reference P 43 21 2 (hand only (needs anomalous)); labelled P 43 21 2 from the model |
| 8dz7 | open | pass | P 21 21 21 | P 21 21 21 | 0.08 | 0.998 | 1.19 | 1.34 | +11.2% | 37.2 | 3.2 | 3.0% | 2.7% | 0.999 | 35.1 | - | - | 0.118 | 0.068 | 0.970 | 0.128 | 0.122 | 0.136 | 0.942 | 5.130 | 0.172 | 0.174 | 0.988 | -0.008 | ACCEPTED | 7 |  |
| 8egn | open | pass | P 21 21 21 | P 21 21 21 | 0.12 | 1.002 | 1.63 | 1.95 | +16.6% | 91.3 | 5.4 | 6.5% | 3.8% | 0.999 | 21.7 | - | - | 0.198 | 0.141 | 0.949 | 0.211 | 0.204 | 0.219 | 0.961 | 2.510 | 0.230 | 0.231 | 0.995 | 0.013 | ACCEPTED | 9 |  |
| 8iya | open | pass | C 1 2 1 | C 1 2 1 | 0.33 | 0.995 | 1.90 | 2.43 | +21.9% | 97.5 | 5.6 | 22.4% | 11.7% | 0.988 | 5.8 | - | - | 0.248 | 0.049 | 0.945 | 0.235 | 0.249 | 0.247 | 0.950 | 0.230 | 0.257 | 0.254 | 1.010 | 0.004 | ACCEPTED | 8 |  |
| 8k1g | open | pass | I 4 2 2 | I 4 2 2 | 0.76 | 1.018 | 1.62 | 2.09 | +22.3% | 99.7 | 19.2 | 25.6% | 6.9% | 0.998 | 11.6 | - | - | 0.206 | 0.188 | 0.960 | 0.225 | 0.225 | 0.207 | 1.086 | 2.240 | 0.209 | 0.215 | 0.970 | -0.109 | ACCEPTED | 18 |  |
| 8oic | open | pass | P 1 | P 1 | 0.03 | 1.000 | 2.34 | 2.80 | +16.4% | 98.2 | 3.6 | 24.7% | 4.7% | 0.988 | 19.3 | - | - | 0.238 | 0.113 | 0.933 | 0.248 | 0.246 | 0.251 | 0.988 | 0.410 | 0.250 | 0.260 | 0.960 | 0.053 | ACCEPTED | 21 |  |
| 8owm | open | pass | P 1 | P 1 | 0.06 | 0.999 | 1.50 | 1.70 | +12.0% | 96.4 | 3.6 | 10.8% | 3.5% | 0.998 | 21.1 | - | - | 0.164 | 0.104 | 0.971 | 0.174 | 0.172 | 0.172 | 1.011 | 1.320 | 0.182 | 0.186 | 0.983 | 0.046 | ACCEPTED | 30 |  |
| 8pqd | open | pass | P 21 21 21 | P 21 21 21 | 0.06 | 1.000 | 1.31 | 1.50 | +12.5% | 95.1 | 13.5 | 8.9% | 5.5% | 0.999 | 14.7 | - | - | 0.184 | 0.198 | 0.962 | 0.204 | 0.199 | 0.194 | 1.048 | 3.530 | 0.210 | 0.209 | 1.003 | 0.037 | ACCEPTED | 37 |  |
| 8qaw | open | pass | R 3:H | H 3 | 0.06 | 0.998 | 1.30 | 1.55 | +15.9% | 99.4 | 10.0 | 12.3% | 7.7% | 0.998 | 10.8 | - | - | 0.142 | 0.176 | 0.958 | 0.155 | 0.159 | 0.161 | 0.963 | 11.320 | 0.176 | 0.182 | 0.968 | 0.018 | ACCEPTED | 82 |  |
| 8qj5 | open | pass | P 1 21 1 | P 1 21 1 | 0.51 | 0.986 | 1.43 | 1.63 | +12.5% | 99.5 | 6.5 | 16.5% | 7.6% | 0.996 | 8.3 | - | - | 0.181 | 0.126 | 0.953 | 0.197 | 0.195 | 0.190 | 1.036 | 1.410 | 0.207 | 0.193 | 1.071 | 0.021 | ACCEPTED | 12 |  |
| 8qq7 | open | pass | P 62 2 2 | P 64 2 2 | 0.61 | 1.018 | 3.21 | 3.62 | +11.5% | 99.6 | 25.4 | 19.5% | 11.6% | 0.998 | 6.0 | - | - | 0.388 | 0.297 | 0.447 | 0.396 | 0.392 | 0.320 | 1.239 | 0.620 | 0.343 | 0.322 | 1.066 | -0.116 | ACCEPTED | 7 | P 62 2 2 vs reference P 64 2 2 (hand only (needs anomalous)); labelled P 64 2 2 from the model |
| 8r5r | open | pass | P 21 21 21 | P 21 21 21 | 0.16 | 1.002 | 2.79 | 3.08 | +9.4% | 99.7 | 10.1 | 27.4% | 4.7% | 0.997 | 18.9 | - | - | 0.264 | 0.156 | 0.883 | 0.287 | 0.277 | 0.252 | 1.141 | 0.310 | 0.255 | 0.252 | 1.014 | -0.023 | ACCEPTED | 15 |  |
| 8rud | open | pass | P 1 21 1 | P 1 21 1 | 0.42 | 0.988 | 1.65 | 2.10 | +21.4% | 99.7 | 6.6 | 32.2% | 6.3% | 0.992 | 12.5 | - | - | 0.247 | 0.091 | 0.903 | 0.256 | 0.253 | 0.262 | 0.977 | 0.780 | 0.243 | 0.261 | 0.931 | 0.048 | ACCEPTED | 29 |  |
| 8s38 | open | pass | I 2 2 2 | I 21 21 21 | 0.17 | 0.995 | 1.64 | 1.89 | +13.3% | 99.6 | 6.7 | 8.7% | 3.4% | 0.999 | 22.5 | - | - | 0.179 | 0.143 | 0.962 | 0.185 | 0.187 | 0.187 | 0.988 | 2.300 | 0.203 | 0.204 | 0.999 | 0.026 | ACCEPTED | 29 | I 2 2 2 vs reference I 21 21 21 (UNDECIDABLE from intensities) |
| 8sa8 | open | pass | I 1 2 1 | I 1 2 1 | 0.01 | 1.000 | 1.11 | 1.30 | +14.5% | 86.5 | 7.2 | 11.8% | 3.7% | 0.999 | 21.7 | - | - | 0.155 | 0.148 | 0.971 | 0.170 | 0.171 | 0.152 | 1.116 | 3.790 | 0.182 | 0.185 | 0.981 | 0.045 | ACCEPTED | 38 |  |
| 8sqo | open | pass | P 4 3 2 | P 4 3 2 | 0.15 | 0.995 | 1.31 | 1.55 | +15.2% | 99.7 | 69.7 | 25.2% | 6.1% | 1.000 | 13.9 | - | - | 0.185 | 0.113 | 0.963 | 0.200 | 0.193 | 0.177 | 1.129 | 6.550 | 0.189 | 0.193 | 0.982 | 0.031 | ACCEPTED | 17 |  |
| 8sqq | open | pass | F 4 3 2 | F 4 3 2 | 0.18 | 0.995 | 1.90 | 2.25 | +15.6% | 99.6 | 39.2 | 25.2% | 5.3% | 0.999 | 17.8 | - | - | 0.211 | 0.109 | 0.966 | 0.206 | 0.218 | 0.245 | 0.840 | 3.170 | 0.242 | 0.257 | 0.941 | 0.016 | ACCEPTED | 48 |  |
| 8sqt | open | pass | F 4 3 2 | F 4 3 2 | 0.10 | 0.997 | 1.83 | 2.20 | +16.8% | 99.7 | 38.9 | 21.0% | 4.3% | 1.000 | 24.1 | - | - | 0.222 | 0.147 | 0.965 | 0.225 | 0.233 | 0.262 | 0.858 | 2.880 | 0.267 | 0.257 | 1.037 | 0.026 | ACCEPTED | 21 |  |
| 8t7r | open | pass | C 1 2 1 | C 1 2 1 | 0.39 | 0.989 | 3.30 | 3.84 | +14.0% | 99.1 | 4.0 | 32.7% | 7.0% | 0.985 | 10.2 | - | - | 0.281 | 0.098 | 0.819 | 0.285 | 0.291 | 0.263 | 1.088 | 0.370 | 0.290 | 0.283 | 1.025 | 0.032 | ACCEPTED | 32 |  |
| 8tha | open | pass | P 62 | P 64 | 0.20 | 0.994 | 1.34 | 1.68 | +20.3% | 99.2 | 19.3 | 15.8% | 3.3% | 0.999 | 26.2 | - | - | 0.210 | 0.095 | 0.962 | 0.219 | 0.215 | 0.215 | 1.020 | 4.370 | 0.214 | 0.220 | 0.973 | 0.042 | ACCEPTED | 9 | P 62 vs reference P 64 (hand only (needs anomalous)); labelled P 64 from the model |
| 8tyy | open | pass | F 4 3 2 | F 4 3 2 | 0.02 | 1.001 | 1.27 | 1.68 | +24.3% | 97.4 | 38.1 | 17.1% | 5.2% | 0.999 | 16.1 | - | - | 0.161 | 0.150 | 0.973 | 0.177 | 0.173 | 0.163 | 1.089 | 13.310 | 0.158 | 0.163 | 0.975 | 0.004 | ACCEPTED | 70 |  |
| 8u0i | open | pass | P 41 21 2 | P 43 21 2 | 0.08 | 1.000 | 1.38 | 1.54 | +10.3% | 98.3 | 11.0 | 8.3% | 3.5% | 0.999 | 16.4 | - | - | 0.179 | 0.055 | 0.965 | 0.182 | 0.182 | 0.210 | 0.868 | 3.400 | 0.213 | 0.210 | 1.014 | 0.023 | ACCEPTED | 10 | P 41 21 2 vs reference P 43 21 2 (hand only (needs anomalous)); labelled P 43 21 2 from the model |
| 8v2t | open | pass | P 42 21 2 | P 42 21 2 | 0.20 | 1.006 | 1.15 | 1.40 | +17.8% | 87.7 | 9.8 | 8.0% | 4.9% | 0.999 | 12.3 | - | - | 0.167 | 0.210 | 0.970 | 0.180 | 0.179 | 0.163 | 1.105 | 10.990 | 0.158 | 0.165 | 0.959 | 0.025 | ACCEPTED | 14 |  |
| 8v4j | open | pass | P 42 21 2 | P 42 21 2 | 0.09 | 0.998 | 1.10 | 1.31 | +16.0% | 89.8 | 11.4 | 5.5% | 3.1% | 1.000 | 21.8 | - | - | 0.170 | 0.109 | 0.966 | 0.176 | 0.175 | 0.172 | 1.023 | 12.360 | 0.169 | 0.172 | 0.984 | 0.009 | ACCEPTED | 19 |  |
| 8v4o | open | pass | P 61 2 2 | P 61 2 2 | 0.06 | 0.999 | 2.12 | 2.70 | +21.6% | 99.7 | 20.4 | 30.8% | 5.9% | 0.998 | 15.4 | - | - | 0.235 | 0.150 | 0.945 | 0.251 | 0.252 | 0.240 | 1.046 | 0.970 | 0.247 | 0.247 | 0.997 | 0.053 | ACCEPTED | 27 |  |
| 8xbp | open | pass | C 1 2 1 | C 1 2 1 | 0.19 | 0.999 | 1.68 | 1.99 | +15.4% | 83.5 | 6.7 | 11.0% | 4.0% | 0.999 | 18.8 | - | - | 0.312 | 0.193 | 0.891 | 0.330 | 0.322 | 0.288 | 1.146 | 1.160 | 0.330 | 0.309 | 1.065 | 0.236 | ACCEPTED | 17 |  |
| 8xte | open | pass | P 31 2 1 | P 32 | 0.07 | 1.002 | 1.64 | 1.99 | +17.6% | 99.5 | 9.4 | 25.1% | 7.8% | 0.996 | 12.4 | - | - | 0.275 | 0.128 | 0.913 | 0.287 | 0.284 | 0.219 | 1.309 | 0.950 | 0.290 | 0.290 | 0.998 | 0.039 | ACCEPTED | 22 | P 31 2 1 vs reference P 32: accepted alternative P 31 2 1 - a knife-edge this battery does not decide |
| 8xtf | open | pass | R 3 2:H | H 3 2 | 0.23 | 1.006 | 1.84 | 2.13 | +13.6% | 99.6 | 18.4 | 71.4% | 16.2% | 0.989 | 7.9 | - | - | 0.192 | 0.038 | 0.964 | 0.185 | 0.194 | 0.210 | 0.883 | 1.410 | 0.209 | 0.218 | 0.959 | -0.017 | ACCEPTED | 27 |  |
| 8xtg | open | pass | P 31 2 1 | P 32 | 0.05 | 1.001 | 1.55 | 2.00 | +22.5% | 99.7 | 10.0 | 26.7% | 10.1% | 0.994 | 7.6 | - | - | 0.273 | 0.152 | 0.902 | 0.287 | 0.286 | 0.211 | 1.357 | 0.880 | 0.280 | 0.280 | 1.001 | 0.037 | ACCEPTED | 21 | P 31 2 1 vs reference P 32: accepted alternative P 31 2 1 - a knife-edge this battery does not decide |
| 8y74 | open | pass | C 1 2 1 | C 1 2 1 | 0.36 | 0.992 | 1.69 | 1.90 | +11.2% | 97.7 | 6.2 | 13.0% | 7.7% | 0.997 | 8.8 | - | - | 0.214 | 0.100 | 0.938 | 0.224 | 0.220 | 0.240 | 0.934 | 1.210 | 0.257 | 0.267 | 0.963 | -0.028 | ACCEPTED | 8 |  |
| 8ys9 | open | pass | P 21 21 21 | P 21 21 21 | 0.20 | 0.998 | 1.31 | 1.46 | +10.2% | 99.7 | 13.4 | 13.2% | 4.6% | 0.999 | 15.3 | - | - | 0.176 | 0.107 | 0.962 | 0.189 | 0.183 | 0.197 | 0.958 | 3.110 | 0.209 | 0.213 | 0.985 | 0.096 | ACCEPTED | 19 |  |
| 9b22 | open | pass | P 1 21 1 | P 1 21 1 | 0.07 | 1.002 | 1.14 | 1.30 | +12.1% | 77.1 | 6.1 | 6.2% | 3.5% | 0.999 | 16.4 | - | - | 0.159 | 0.103 | 0.968 | 0.165 | 0.163 | 0.164 | 1.008 | 0.060 | 0.195 | 0.194 | 1.005 | -0.039 | ACCEPTED | 11 |  |
| 9bn8 | open | pass | P 41 | P 41 | 0.10 | 0.997 | 1.19 | 1.35 | +11.7% | 93.8 | 11.5 | 8.0% | 3.9% | 1.000 | 19.8 | - | - | 0.151 | 0.126 | 0.967 | 0.162 | 0.159 | 0.158 | 1.025 | 3.800 | 0.178 | 0.182 | 0.977 | 0.019 | ACCEPTED | 13 |  |
| 9c18 | open | pass | P 1 | P 1 | 0.74 | 0.984 | 1.74 | 1.90 | +8.6% | 97.5 | 3.6 | 26.2% | 8.6% | 0.988 | 10.5 | - | - | 0.219 | 0.071 | 0.945 | 0.219 | 0.223 | 0.229 | 0.957 | 0.730 | 0.227 | 0.234 | 0.971 | -0.019 | ACCEPTED | 6 |  |
| 9chw | open | pass | P 61 | P 61 | 0.04 | 1.001 | 1.60 | 2.16 | +25.9% | 72.5 | 3.1 | 5.7% | 3.3% | 0.998 | 21.2 | - | - | 0.180 | 0.139 | 0.962 | 0.184 | 0.186 | 0.210 | 0.878 | 1.750 | 0.215 | 0.214 | 1.004 | -0.008 | ACCEPTED | 19 |  |
| 9crw | open | pass | P 1 21 1 | P 1 21 1 | 0.24 | 0.994 | 2.28 | 2.49 | +8.3% | 97.3 | 7.0 | 8.7% | 3.7% | 0.999 | 15.3 | - | - | 0.247 | 0.122 | 0.954 | 0.265 | 0.261 | 0.278 | 0.954 | 0.680 | 0.297 | 0.293 | 1.013 | -0.019 | ACCEPTED | 11 |  |
| 9e2t | open | pass | P 1 | P 1 | 0.10 | 0.999 | 2.35 | 2.28 | -3.3% | 91.6 | 5.7 | 29.2% | 7.3% | 0.991 | 6.6 | - | - | 0.229 | 0.052 | 0.929 | 0.232 | 0.233 | 0.242 | 0.958 | 0.380 | 0.255 | 0.258 | 0.986 | -0.016 | ACCEPTED | 31 |  |
| 9ea5 | open | pass | P 1 21 1 | P 1 21 1 | 0.11 | 0.997 | 1.66 | 2.00 | +16.9% | 92.3 | 6.7 | 18.0% | 4.3% | 0.997 | 26.8 | - | - | 0.195 | 0.107 | 0.953 | 0.201 | 0.204 | 0.207 | 0.972 | 1.210 | 0.212 | 0.215 | 0.986 | 0.041 | ACCEPTED | 12 |  |
| 9fcf | open | pass | P 4 | P 4 | 0.21 | 1.001 | 1.78 | 2.36 | +24.7% | 99.7 | 12.8 | 34.9% | 10.3% | 0.995 | 7.1 | - | - | 0.285 | 0.075 | 0.936 | 0.292 | 0.288 | 0.257 | 1.136 | 0.790 | 0.269 | 0.275 | 0.978 | 0.025 | ACCEPTED | 27 |  |
| 9fcg | open | pass | P 4 | P 4 | 0.08 | 1.000 | 1.38 | 1.54 | +10.1% | 89.9 | 11.4 | 14.6% | 8.4% | 0.997 | 9.5 | - | - | 0.180 | 0.112 | 0.957 | 0.189 | 0.191 | 0.198 | 0.954 | 2.350 | 0.202 | 0.201 | 1.004 | 0.062 | ACCEPTED | 23 |  |
| 9fhc | open | pass | I 2 3 | I 2 3 | 0.27 | 0.992 | 1.90 | 2.20 | +13.7% | 94.5 | 18.4 | 19.3% | 5.2% | 0.998 | 10.8 | - | - | 0.238 | 0.106 | 0.915 | 0.247 | 0.245 | 0.238 | 1.040 | 1.380 | 0.247 | 0.239 | 1.030 | -0.017 | ACCEPTED | 26 |  |
| 9gdj | open | pass | P 41 21 2 | P 41 21 2 | 0.04 | 0.999 | 1.39 | 1.47 | +5.3% | 99.7 | 13.1 | 11.4% | 6.1% | 0.999 | 12.9 | - | - | 0.154 | 0.193 | 0.968 | 0.171 | 0.175 | 0.175 | 0.977 | 2.890 | 0.198 | 0.194 | 1.020 | -0.016 | ACCEPTED | 82 |  |
| 9gjx | open | pass | P 1 21 1 | P 1 21 1 | 0.16 | 0.996 | 2.07 | 2.40 | +13.8% | 96.6 | 6.7 | 16.2% | 3.1% | 0.997 | 39.3 | - | - | 0.192 | 0.149 | 0.951 | 0.225 | 0.216 | 0.219 | 1.024 | 0.800 | 0.235 | 0.227 | 1.036 | -0.025 | ACCEPTED | 17 |  |
| 9gqg | open | pass | P 31 2 1 | P 32 2 1 | 0.01 | 1.000 | 1.82 | 2.00 | +8.8% | 99.8 | 7.7 | 12.3% | 6.6% | 0.998 | 11.9 | - | - | 0.233 | 0.146 | 0.915 | 0.250 | 0.249 | 0.261 | 0.959 | 1.270 | 0.277 | 0.267 | 1.040 | 0.046 | ACCEPTED | 12 | P 31 2 1 vs reference P 32 2 1 (hand only (needs anomalous)); labelled P 32 2 1 from the model |
| 9h0q | open | pass | R 3 2:H | H 3 2 | 0.42 | 0.990 | 2.11 | 2.55 | +17.2% | 99.7 | 10.7 | 17.0% | 4.5% | 0.998 | 18.2 | - | - | 0.206 | 0.123 | 0.934 | 0.218 | 0.223 | 0.222 | 0.982 | 1.160 | 0.233 | 0.236 | 0.989 | -0.022 | ACCEPTED | 27 |  |
| 9hnc | open | fail | P 1 21 1 | P 1 2 1 | 0.07 | 0.999 | 1.64 | 1.88 | +13.0% | 91.0 | 7.0 | 12.8% | 5.3% | 0.998 | 13.6 | - | - | 0.245 | 0.151 | 0.948 | 0.254 | 0.253 | 0.211 | 1.205 | 0.880 | 0.241 | 0.247 | 0.976 | -0.234 | ACCEPTED | 24 | P 1 21 1 vs reference P 1 2 1 |
| 9hs7 | open | pass | P 61 | P 65 | 0.12 | 0.998 | 1.66 | 1.70 | +2.5% | 99.8 | 10.2 | 11.8% | 5.1% | 0.999 | 11.5 | - | - | 0.210 | 0.360 | 0.966 | 0.242 | 0.232 | 0.239 | 1.013 | 1.220 | 0.244 | 0.255 | 0.955 | -0.084 | ACCEPTED | 14 | P 61 vs reference P 65 (hand only (needs anomalous)); labelled P 65 from the model |
| 9i0a | open | pass | P 21 21 2 | P 21 21 2 | 0.36 | 1.008 | 1.80 | 2.22 | +19.0% | 98.8 | 12.7 | 20.8% | 5.7% | 0.998 | 11.5 | - | - | 0.229 | 0.058 | 0.957 | 0.233 | 0.235 | 0.237 | 0.985 | 0.910 | 0.256 | 0.259 | 0.989 | 0.143 | ACCEPTED | 38 |  |
| 9i80 | open | pass | P 41 | P 41 | 0.11 | 1.002 | 1.59 | 1.95 | +18.4% | 99.7 | 13.3 | 24.5% | 10.5% | 0.992 | 6.8 | - | - | 0.217 | 0.132 | 0.872 | 0.221 | 0.225 | 0.203 | 1.089 | 1.900 | 0.212 | 0.207 | 1.023 | 0.001 | ACCEPTED | 35 |  |
| 9ig7 | open | pass | P 21 21 2 | P 21 21 2 | 0.21 | 0.995 | 2.02 | 2.60 | +22.5% | 99.7 | 13.8 | 21.2% | 7.3% | 0.992 | 11.0 | - | - | 0.232 | 0.086 | 0.932 | 0.249 | 0.239 | 0.259 | 0.961 | 0.820 | 0.285 | 0.277 | 1.028 | 0.017 | ACCEPTED | 40 |  |
| 9ih9 | open | pass | C 1 2 1 | C 1 2 1 | 0.21 | 0.997 | 1.40 | 1.70 | +17.8% | 95.9 | 2.4 | 11.2% | 5.0% | 0.996 | 12.7 | - | - | 0.199 | 0.071 | 0.952 | 0.206 | 0.203 | 0.203 | 1.017 | 1.020 | 0.203 | 0.202 | 1.004 | -0.020 | ACCEPTED | 16 |  |
| 9jq9 | open | pass | P 21 21 21 | P 21 21 21 | 0.17 | 0.996 | 1.65 | 1.90 | +13.2% | 84.9 | 10.7 | 6.9% | 4.3% | 0.999 | 19.3 | - | - | 0.212 | 0.147 | 0.940 | 0.241 | 0.222 | 0.237 | 1.019 | 4.760 | 0.241 | 0.239 | 1.005 | -0.007 | ACCEPTED | 5 |  |
| 9jzo | open | pass | P 1 | P 1 | 0.14 | 0.996 | 1.15 | 1.40 | +18.0% | 61.2 | 3.3 | 5.5% | 4.2% | 0.997 | 8.3 | - | - | 0.181 | 0.037 | 0.958 | 0.178 | 0.181 | 0.195 | 0.917 | 4.440 | 0.204 | 0.194 | 1.050 | 0.022 | ACCEPTED | 8 |  |
| 9khr | open | pass | P 21 21 21 | P 21 21 21 | 0.14 | 0.998 | 1.40 | 2.00 | +29.8% | 97.8 | 6.6 | 18.7% | 11.8% | 0.994 | 9.1 | - | - | 0.241 | 0.126 | 0.941 | 0.258 | 0.253 | 0.235 | 1.101 | 2.020 | 0.247 | 0.249 | 0.993 | 0.037 | ACCEPTED | 10 |  |
| 9lxl | open | pass | P 41 21 2 | P 41 21 2 | 0.62 | 1.015 | 2.08 | 2.19 | +5.2% | 99.7 | 14.7 | 42.1% | 10.1% | 0.997 | 6.2 | - | - | 0.300 | 0.092 | 0.898 | 0.313 | 0.298 | 0.234 | 1.340 | 0.750 | 0.304 | 0.286 | 1.065 | -0.275 | ACCEPTED | 18 |  |
| 9mh4 | open | pass | P 21 3 | P 21 3 | 0.31 | 0.991 | 2.78 | 3.05 | +8.7% | 99.7 | 40.5 | 20.0% | 4.9% | 1.000 | 13.8 | - | - | 0.227 | 0.168 | 0.925 | 0.234 | 0.236 | 0.215 | 1.089 | 1.000 | 0.242 | 0.238 | 1.016 | 0.006 | ACCEPTED | 13 |  |
| 9min | open | pass | P 21 21 21 | P 21 21 21 | 0.52 | 0.986 | 1.95 | 2.05 | +5.1% | 99.5 | 16.6 | 35.6% | 8.4% | 0.997 | 10.1 | - | - | 0.269 | 0.082 | 0.936 | 0.275 | 0.274 | 0.267 | 1.028 | 0.930 | 0.294 | 0.311 | 0.946 | -0.023 | ACCEPTED | 53 |  |
| 9o0h | open | pass | P 21 21 21 | P 21 21 21 | 0.34 | 0.991 | 2.01 | 2.24 | +10.1% | 99.6 | 12.7 | 67.7% | 13.5% | 0.985 | 5.4 | - | - | 0.241 | 0.070 | 0.944 | 0.251 | 0.245 | 0.249 | 1.008 | 0.340 | 0.263 | 0.267 | 0.985 | 0.040 | ACCEPTED | 27 |  |
| 9p7q | open | pass | C 1 2 1 | C 1 2 1 | 0.13 | 1.003 | 1.78 | 2.21 | +19.5% | 90.1 | 2.7 | 29.8% | 9.1% | 0.986 | 10.6 | - | - | 0.269 | 0.052 | 0.947 | 0.282 | 0.271 | 0.259 | 1.090 | 0.730 | 0.268 | 0.261 | 1.026 | -0.036 | ACCEPTED | 9 |  |
| 9pbb | open | pass | C 1 2 1 | C 1 2 1 | 0.15 | 0.997 | 1.80 | 2.17 | +17.1% | 76.8 | 2.5 | 21.6% | 6.9% | 0.994 | 15.9 | - | - | 0.231 | 0.044 | 0.974 | 0.234 | 0.233 | 0.223 | 1.048 | 0.410 | 0.232 | 0.238 | 0.972 | -0.093 | ACCEPTED | 10 |  |
| 9q41 | open | pass | C 2 2 21 | C 2 2 21 | 0.21 | 1.003 | 1.68 | 1.95 | +14.1% | 99.7 | 6.8 | 31.7% | 13.3% | 0.982 | 7.5 | - | - | 0.192 | 0.043 | 0.961 | 0.192 | 0.194 | 0.213 | 0.903 | 0.350 | 0.208 | 0.214 | 0.974 | 0.053 | ACCEPTED | 20 |  |
| 9q66 | open | pass | P 1 21 1 | P 1 21 1 | 0.39 | 0.989 | 2.07 | 2.01 | -2.8% | 99.7 | 7.1 | 30.9% | 8.1% | 0.990 | 13.1 | - | - | 0.201 | 0.084 | 0.904 | 0.214 | 0.213 | 0.266 | 0.804 | 0.670 | 0.280 | 0.275 | 1.020 | -0.024 | ACCEPTED | 17 |  |
| 9qvv | open | pass | I 2 2 2 | I 2 2 2 | 0.08 | 1.001 | 2.53 | 2.72 | +7.1% | 89.4 | 13.8 | 10.8% | 2.2% | 1.000 | 38.0 | - | - | 0.247 | 0.229 | 0.883 | 0.251 | 0.264 | 0.279 | 0.897 | 1.660 | 0.259 | 0.273 | 0.950 | -0.034 | ACCEPTED | 16 |  |
| 9qw2 | open | pass | P 1 21 1 | P 1 21 1 | 0.62 | 0.996 | 1.82 | 1.92 | +5.2% | 99.7 | 3.6 | 22.3% | 7.5% | 0.960 | 6.4 | - | - | 0.244 | 0.046 | 0.906 | 0.253 | 0.247 | 0.212 | 1.192 | 0.130 | 0.267 | 0.220 | 1.213 | -0.325 | ACCEPTED | 15 |  |
| 9qw8 | open | pass | P 1 | P 1 | 0.67 | 0.993 | 1.69 | 1.80 | +6.2% | 97.3 | 3.4 | 27.0% | 12.2% | 0.975 | 5.2 | - | - | 0.323 | 0.141 | 0.831 | 0.329 | 0.331 | 0.243 | 1.355 | 0.320 | 0.346 | 0.251 | 1.381 | -0.422 | ACCEPTED | 29 |  |
| 9rci | open | pass | P 1 | P 1 | 0.33 | 0.995 | 1.69 | 1.66 | -1.9% | 96.8 | 3.5 | 21.3% | 8.3% | 0.988 | 7.5 | - | - | 0.264 | 0.087 | 0.875 | 0.270 | 0.271 | 0.283 | 0.952 | 0.340 | 0.290 | 0.278 | 1.044 | -0.129 | ACCEPTED | 11 |  |
| 9rcs | open | pass | P 1 21 1 | P 1 21 1 | 0.85 | 1.020 | 3.28 | 3.01 | -8.9% | 99.8 | 7.0 | 23.1% | 9.7% | 0.995 | 7.4 | - | - | 0.318 | 0.117 | 0.512 | 0.341 | 0.325 | 0.317 | 1.078 | 0.450 | 0.339 | 0.336 | 1.009 | -0.211 | ACCEPTED | 10 |  |
| 9rp9 | open | pass | C 1 2 1 | C 1 2 1 | 0.25 | 0.994 | 1.96 | 2.10 | +6.9% | 99.7 | 6.2 | 16.4% | 4.7% | 0.998 | 28.5 | - | - | 0.202 | 0.125 | 0.928 | 0.234 | 0.227 | 0.222 | 1.055 | 2.310 | 0.241 | 0.227 | 1.060 | 0.052 | ACCEPTED | 12 |  |
| 9s02 | open | pass | P 21 21 2 | P 21 21 2 | 0.09 | 0.998 | 1.43 | 1.65 | +13.3% | 98.9 | 12.5 | 10.5% | 3.3% | 0.999 | 25.6 | - | - | 0.180 | 0.090 | 0.962 | 0.186 | 0.187 | 0.193 | 0.966 | 2.260 | 0.195 | 0.202 | 0.966 | 0.038 | ACCEPTED | 23 |  |
| 9sl0 | open | pass | P 21 21 21 | P 21 21 21 | 0.39 | 0.991 | 1.37 | 1.60 | +14.6% | 99.4 | 12.4 | 8.0% | 3.7% | 1.000 | 20.0 | - | - | 0.245 | 0.150 | 0.912 | 0.254 | 0.255 | 0.264 | 0.963 | 2.230 | 0.268 | 0.270 | 0.992 | 0.003 | ACCEPTED | 32 |  |
| 9t6s | open | pass | P 21 21 21 | P 21 21 21 | 0.41 | 0.989 | 1.75 | 2.00 | +12.7% | 95.9 | 5.2 | 10.9% | 3.6% | 0.999 | 28.4 | - | - | 0.215 | 0.029 | 0.967 | 0.231 | 0.216 | 0.241 | 0.955 | 2.440 | 0.239 | 0.253 | 0.948 | 0.086 | ACCEPTED | 16 |  |
| 9upt | open | pass | P 6 | P 6 | 0.20 | 0.994 | 2.03 | 2.37 | +14.4% | 99.7 | 5.7 | 24.4% | 10.8% | 0.989 | 6.5 | - | - | 0.218 | 0.088 | 0.944 | 0.218 | 0.225 | 0.215 | 1.016 | 1.320 | 0.228 | 0.216 | 1.057 | -0.046 | ACCEPTED | 17 |  |
| 9v16 | open | pass | P 41 21 2 | P 41 21 2 | 0.20 | 0.998 | 2.91 | 3.45 | +15.8% | 99.7 | 13.9 | 33.0% | 4.8% | 0.997 | 15.2 | - | - | 0.262 | 0.079 | 0.877 | 0.268 | 0.268 | 0.235 | 1.140 | 0.390 | 0.233 | 0.233 | 1.000 | 0.083 | ACCEPTED | 38 |  |
| 9vyb | open | pass | P 21 21 21 | P 21 21 21 | 0.41 | 0.988 | 1.67 | 2.12 | +21.1% | 87.4 | 10.1 | 8.3% | 3.5% | 1.000 | 22.2 | - | - | 0.247 | 0.070 | 0.932 | 0.254 | 0.249 | 0.269 | 0.941 | 0.410 | 0.262 | 0.264 | 0.995 | 0.008 | ACCEPTED | 28 |  |
| 9w3y | open | pass | P 21 21 21 | P 21 21 21 | 0.33 | 1.004 | 1.22 | 1.50 | +18.9% | 99.7 | 6.7 | 24.3% | 5.2% | 0.997 | 18.6 | - | - | 0.185 | 0.087 | 0.973 | 0.196 | 0.195 | 0.198 | 0.990 | 4.900 | 0.216 | 0.215 | 1.002 | 0.042 | ACCEPTED | 9 |  |
| 9yl4 | open | pass | P 21 21 21 | P 21 21 21 | 0.07 | 1.000 | 3.61 | 3.70 | +2.5% | 99.7 | 13.4 | 31.0% | 9.2% | 0.997 | 9.8 | - | - | 0.293 | 0.064 | 0.886 | 0.302 | 0.297 | 0.283 | 1.067 | 5.780 | 0.284 | 0.288 | 0.987 | -0.019 | ACCEPTED | 15 |  |
| 9yzk | open | pass | I 1 2 1 | I 1 2 1 | 0.26 | 0.996 | 3.87 | 5.10 | +24.1% | 98.7 | 3.3 | 31.8% | 4.0% | 0.999 | 8.8 | - | - | 0.323 | 0.115 | 0.917 | 0.330 | 0.325 | 0.304 | 1.087 | 0.120 | 0.308 | 0.312 | 0.989 | 0.043 | ACCEPTED | 8 |  |
| 9z44 | open | pass | I 1 2 1 | I 1 2 1 | 1.25 | 0.965 | 6.78 | 7.20 | +5.8% | 98.4 | 3.3 | 21.7% | 9.1% | 0.974 | 9.3 | - | - | 0.333 | 0.096 | 0.822 | 0.326 | 0.336 | 0.345 | 0.944 | 0.030 | 0.365 | 0.351 | 1.040 | 0.059 | ACCEPTED | 10 |  |
| 9z72 | open | pass | P 31 2 1 | P 31 2 1 | 0.14 | 1.004 | 2.00 | 2.38 | +16.0% | 99.7 | 9.8 | 93.0% | 11.5% | 0.988 | 15.0 | - | - | 0.241 | 0.040 | 0.942 | 0.256 | 0.244 | 0.269 | 0.950 | 0.670 | 0.276 | 0.277 | 0.996 | 0.032 | ACCEPTED | 22 |  |
| 9zlo | open | pass | P 21 21 21 | P 21 21 21 | 0.26 | 0.996 | 1.56 | 2.00 | +21.8% | 99.6 | 12.7 | 12.0% | 3.9% | 0.999 | 23.5 | - | - | 0.221 | 0.065 | 0.940 | 0.230 | 0.226 | 0.219 | 1.051 | 1.730 | 0.223 | 0.222 | 1.005 | -0.024 | ACCEPTED | 14 |  |
| 9zm0 | open | pass | P 1 21 1 | P 1 21 1 | 0.70 | 0.983 | 1.79 | 2.10 | +14.7% | 99.7 | 6.5 | 24.1% | 10.0% | 0.996 | 8.9 | - | - | 0.256 | 0.081 | 0.956 | 0.276 | 0.258 | 0.298 | 0.926 | 4.650 | 0.300 | 0.302 | 0.991 | -0.028 | ACCEPTED | 6 |  |
| 9zmu | open | pass | P 61 2 2 | P 65 2 2 | 0.07 | 1.001 | 1.71 | 1.98 | +13.4% | 99.7 | 30.7 | 30.9% | 7.1% | 0.999 | 11.1 | - | - | 0.277 | 0.159 | 0.901 | 0.283 | 0.289 | 0.294 | 0.962 | 1.320 | 0.302 | 0.304 | 0.996 | 0.011 | ACCEPTED | 22 | P 61 2 2 vs reference P 65 2 2 (hand only (needs anomalous)); labelled P 65 2 2 from the model |
| cuhf2 | open | unscored | P 4 2 2 | - | - | - | 0.51 | - | - | 82.1 | 13.9 | 2.8% | 2.1% | 1.000 | 44.6 | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | 10 | no reference to score against |
| cytidine | open | pass | P 21 21 21 | P 21 21 21 | 0.33 | 0.994 | 0.58 | - | - | 90.9 | 3.6 | 9.7% | 8.6% | 0.996 | 8.6 | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | 5 |  |
| dnba | open | pass | C 1 2/c 1 | C 1 2/c 1 | 0.09 | 1.000 | 0.81 | 0.48 | -68.3% | 76.0 | 2.7 | 2.5% | 1.8% | 1.000 | 39.0 | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | 4 |  |
| lalanine | open | pass | P 21 21 21 | P 21 21 21 | 0.09 | 0.999 | 0.65 | - | - | 77.6 | 2.6 | 2.3% | 1.4% | 1.000 | 57.9 | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | 8 |  |
| metformin | open | pass | P 1 21/c 1 | P 1 21/c 1 | 0.17 | 1.001 | 0.51 | 0.45 | -12.9% | 73.5 | 4.8 | 3.1% | 2.8% | 1.000 | 31.2 | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | 4 |  |
| nidppe | open | pass | P 1 21/c 1 | P 1 21/c 1 | 0.28 | 0.998 | 0.51 | 0.77 | +34.3% | 66.6 | 5.3 | 8.0% | 4.1% | 0.999 | 29.5 | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | 4 |  |
| aspirin_x10sa_20keV | inhouse | pass | P 1 21/c 1 | P 1 21/c 1 | 0.04 | 1.000 | 0.66 | 0.68 | +2.6% | 79.5 | 5.9 | 3.0% | 2.2% | 1.000 | 35.5 | 27.4 | - | - | - | - | - | - | - | - | - | - | - | - | - | - | 8 |  |
| aspirin_x10sa_25keV | inhouse | pass | P 1 21/c 1 | P 1 21/c 1 | 0.05 | 1.001 | 0.53 | 0.55 | +3.6% | 79.2 | 6.0 | 3.1% | 2.2% | 1.000 | 33.6 | 29.2 | - | - | - | - | - | - | - | - | - | - | - | - | - | - | 7 |  |
| citricacid_x10sa_20keV | inhouse | pass | P 1 21/c 1 | P 1 21/c 1 | 0.11 | 1.000 | 0.67 | 0.68 | +1.8% | 78.7 | 5.1 | 4.2% | 4.9% | 0.997 | 22.7 | 20.4 | - | - | - | - | - | - | - | - | - | - | - | - | - | - | 8 |  |
| cytc_x06da_1 | inhouse | pass | P 31 2 1 | P 32 2 1 | 0.03 | 0.999 | 1.71 | 1.88 | +9.1% | 98.7 | 18.1 | 9.3% | 3.9% | 1.000 | 17.5 | 24.5 | - | 0.264 | 0.269 | 0.930 | 0.335 | 0.292 | 0.296 | 1.132 | 5.410 | - | - | - | - | ACCEPTED | 8 | P 31 2 1 vs reference P 32 2 1 (screws not judged against XDS); labelled P 32 2 1 from the model |
| cytc_x06da_2 | inhouse | pass | P 31 2 1 | P 32 2 1 | 0.09 | 1.002 | 1.57 | 1.69 | +6.8% | 99.6 | 17.6 | 9.5% | 3.4% | 1.000 | 23.0 | 27.0 | - | 0.253 | 0.215 | 0.927 | 0.306 | 0.278 | 0.286 | 1.068 | 6.240 | - | - | - | - | ACCEPTED | 9 | P 31 2 1 vs reference P 32 2 1 (screws not judged against XDS); labelled P 32 2 1 from the model |
| cytc_x10sa | inhouse | pass | P 31 2 1 | P 32 2 1 | 0.10 | 1.003 | 1.96 | 2.27 | +13.8% | 99.6 | 20.1 | 19.9% | 4.0% | 1.000 | 26.4 | 31.8 | - | 0.262 | 0.256 | 0.939 | 0.356 | 0.287 | 0.340 | 1.046 | 2.740 | - | - | - | - | ACCEPTED | 13 | P 31 2 1 vs reference P 32 2 1 (screws not judged against XDS); labelled P 32 2 1 from the model |
| cytc_x10sa_mr | inhouse | pass | P 31 2 1 | P 32 2 1 | 0.22 | 0.995 | 1.72 | 1.98 | +13.1% | 99.8 | 20.1 | 13.6% | 4.0% | 1.000 | 15.6 | 22.1 | - | 0.269 | 0.160 | 0.943 | 0.337 | 0.281 | 0.319 | 1.058 | 4.650 | - | - | - | - | ACCEPTED | 19 | P 31 2 1 vs reference P 32 2 1 (screws not judged against XDS); labelled P 32 2 1 from the model |
| hepes_x10sa_20keV | inhouse | pass | P b c a | P b c a | 0.14 | 0.998 | 0.66 | 0.68 | +2.8% | 86.6 | 10.3 | 2.7% | 3.7% | 0.999 | 37.0 | 28.5 | - | - | - | - | - | - | - | - | - | - | - | - | - | - | 10 |  |
| insu_H_x06da_notwin | inhouse | pass | R 3:H | R 3 | 0.07 | 0.999 | 1.41 | 1.54 | +8.5% | 91.2 | 8.6 | 6.2% | 4.2% | 0.999 | 20.4 | 17.7 | - | 0.229 | 0.110 | 0.935 | 0.214 | 0.233 | 0.229 | 0.938 | 5.990 | - | - | - | - | ACCEPTED | 5 |  |
| insu_H_x06da_twin | inhouse | pass | R 3:H | R 3 | 0.03 | 1.000 | 1.38 | 1.46 | +4.9% | 90.9 | 8.5 | 12.4% | 11.0% | 0.995 | 6.2 | 6.8 | - | 0.264 | 0.089 | 0.884 | 0.254 | 0.266 | 0.229 | 1.113 | 4.440 | - | - | - | - | ACCEPTED | 6 |  |
| insu_I_x06da_13keV | inhouse | pass | I 2 3 | I 2 3 | 0.03 | 0.999 | 1.46 | 1.64 | +10.9% | 99.9 | 38.8 | 33.2% | 8.4% | 0.999 | - | 18.8 | - | 0.234 | 0.028 | 0.944 | 0.258 | 0.234 | 0.161 | 1.600 | 1.200 | - | - | - | - | ACCEPTED | 8 |  |
| insu_I_x06da_5keV | inhouse | pass | I 2 3 | I 2 3 | 0.04 | 0.999 | 2.43 | 2.45 | +0.9% | 95.5 | 28.1 | 6.6% | 4.5% | 1.000 | 27.9 | 17.5 | - | 0.221 | 0.114 | 0.923 | 0.248 | 0.230 | 0.161 | 1.542 | 8.180 | - | - | - | - | ACCEPTED | 4 |  |
| insu_I_x06da_5keV_2 | inhouse | pass | I 2 3 | I 2 3 | 0.07 | 0.998 | 2.43 | 2.45 | +0.9% | 94.5 | 29.6 | 7.8% | 5.1% | 1.000 | 32.5 | 20.0 | - | 0.236 | 0.310 | 0.862 | 0.335 | 0.311 | 0.161 | 2.083 | 9.350 | - | - | - | - | ACCEPTED | 5 |  |
| insu_I_x06da_6keV | inhouse | pass | I 2 3 | I 2 3 | 0.08 | 0.998 | 2.02 | 2.04 | +0.7% | 95.5 | 28.4 | 6.1% | 4.8% | 1.000 | 20.6 | 17.9 | - | 0.214 | 0.038 | 0.933 | 0.236 | 0.214 | 0.161 | 1.465 | 11.780 | - | - | - | - | ACCEPTED | 5 |  |
| insu_I_x06da_low_isa | inhouse | pass | I 2 3 | I 2 3 | 0.02 | 1.001 | 1.47 | 1.30 | -13.2% | 95.7 | 20.8 | 12.7% | 3.9% | 1.000 | 28.8 | 4.2 | - | 0.221 | 0.096 | 0.947 | 0.246 | 0.224 | 0.161 | 1.530 | 3.200 | - | - | - | - | ACCEPTED | 7 |  |
| insu_I_x06da_ref | inhouse | pass | I 2 3 | I 2 3 | 0.14 | 1.004 | 1.41 | 1.62 | +12.9% | 99.7 | 24.9 | 29.0% | 5.9% | 0.999 | 32.5 | 25.1 | - | 0.226 | 0.086 | 0.944 | 0.244 | 0.228 | 0.161 | 1.518 | 3.320 | - | - | - | - | ACCEPTED | 7 |  |
| insu_I_x06da_weak | inhouse | pass | I 2 3 | I 2 3 | 0.85 | 1.026 | 1.63 | 1.81 | +9.6% | 99.7 | 40.0 | 17.1% | 4.9% | 1.000 | 14.6 | 18.9 | - | 0.286 | 0.148 | 0.921 | 0.318 | 0.288 | 0.161 | 1.978 | 1.990 | - | - | - | - | ACCEPTED | 11 |  |
| kdp_x10sa_20keV | inhouse | pass | I 41 m d | I -4 2 d | 0.04 | 1.001 | 0.66 | 0.74 | +10.3% | 90.9 | 16.7 | 5.5% | 4.8% | 0.998 | 23.9 | 4.1 | - | - | - | - | - | - | - | - | - | - | - | - | - | - | 14 | I 41 m d vs reference I -4 2 d: same Laue class and absences, undecidable from intensities (listed in SPACE_GROUP_ALTERNATIVES) |
| lcystine_x10sa_20keV | inhouse | pass | P 61 2 2 | P 61 2 2 | 0.52 | 0.991 | 0.67 | - | - | 92.7 | 18.6 | 38.4% | 18.9% | 1.000 | 3.9 | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | 17 |  |
| lcystine_x10sa_25keV | inhouse | pass | P 61 2 2 | P 61 2 2 | 0.54 | 0.989 | 0.53 | - | - | 91.1 | 15.7 | 23.2% | 10.8% | 1.000 | 8.2 | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | 17 |  |
| lysoI_micromax_mono | inhouse | pass | P 41 21 2 | P 43 21 2 | 0.06 | 0.999 | 1.37 | 1.65 | +17.0% | 99.0 | 9.7 | 7.0% | 2.9% | 1.000 | 36.5 | 31.4 | - | 0.270 | 0.077 | 0.914 | 0.291 | 0.275 | 0.177 | 1.642 | 3.240 | - | - | - | - | ACCEPTED | 12 | P 41 21 2 vs reference P 43 21 2 (screws not judged against XDS); labelled P 43 21 2 from the model |
| lysoI_micromax_pink | inhouse | pass | P 41 21 2 | P 43 21 2 | 0.04 | 1.000 | 1.39 | 1.65 | +15.6% | 99.4 | 9.9 | 8.1% | 3.2% | 1.000 | 35.5 | 29.2 | - | 0.274 | 0.073 | 0.911 | 0.295 | 0.278 | 0.177 | 1.664 | 2.420 | - | - | - | - | ACCEPTED | 14 | P 41 21 2 vs reference P 43 21 2 (screws not judged against XDS); labelled P 43 21 2 from the model |
| lyso_micromax_mono | inhouse | pass | P 41 21 2 | P 43 21 2 | 0.17 | 1.003 | 1.18 | 1.50 | +21.5% | 79.1 | 8.3 | 5.0% | 2.5% | 1.000 | 41.1 | 39.9 | - | 0.232 | 0.157 | 0.933 | 0.248 | 0.242 | 0.177 | 1.400 | 4.450 | - | - | - | - | ACCEPTED | 12 | P 41 21 2 vs reference P 43 21 2 (screws not judged against XDS); labelled P 43 21 2 from the model |
| lyso_micromax_pink | inhouse | pass | P 41 21 2 | P 43 21 2 | 0.14 | 1.003 | 1.20 | 1.45 | +17.0% | 83.6 | 8.3 | 5.1% | 2.4% | 1.000 | 41.5 | 37.4 | - | 0.235 | 0.181 | 0.932 | 0.257 | 0.250 | 0.177 | 1.451 | 4.370 | - | - | - | - | ACCEPTED | 14 | P 41 21 2 vs reference P 43 21 2 (screws not judged against XDS); labelled P 43 21 2 from the model |
| lyso_x06da_5keV | inhouse | pass | P 41 21 2 | P 41 21 2 | 0.06 | 0.999 | 2.44 | 2.45 | +0.6% | 86.7 | 19.7 | 6.5% | 5.4% | 0.999 | 26.9 | 19.4 | - | 0.279 | 0.172 | 0.835 | 0.296 | 0.295 | 0.177 | 1.671 | 5.860 | - | - | - | - | ACCEPTED | 4 | labelled P 43 21 2 from the model |
| lyso_x06da_atten_wedge | inhouse | pass | P 41 21 2 | P 41 21 2 | 0.32 | 1.007 | 1.20 | 1.26 | +5.1% | 99.7 | 23.7 | 50.6% | 7.5% | 0.998 | 13.2 | 16.6 | - | 0.296 | 0.068 | 0.903 | 0.307 | 0.297 | 0.177 | 1.733 | 1.980 | - | - | - | - | ACCEPTED | 8 | labelled P 43 21 2 from the model |
| lyso_x06da_half_image | inhouse | pass | P 41 21 2 | P 43 21 2 | 0.90 | 1.027 | 1.58 | 1.65 | +4.4% | 99.6 | 9.3 | 79.9% | 22.1% | 0.971 | 4.2 | 6.6 | - | 0.300 | 0.161 | 0.828 | 0.327 | 0.323 | 0.177 | 1.845 | 0.980 | - | - | - | - | ACCEPTED | 11 | P 41 21 2 vs reference P 43 21 2 (screws not judged against XDS); labelled P 43 21 2 from the model |
| lyso_x06da_ice | inhouse | pass | P 41 21 2 | P 4 2 2 | 0.11 | 1.002 | 1.33 | 1.43 | +6.8% | 99.7 | 19.4 | 18.9% | 4.7% | 0.999 | 22.7 | 23.3 | - | 0.287 | 0.110 | 0.911 | 0.312 | 0.291 | 0.177 | 1.763 | 2.570 | - | - | - | - | ACCEPTED | 7 | P 41 21 2 vs reference P 4 2 2 (screws not judged against XDS); labelled P 43 21 2 from the model |
| lyso_x06da_ref | inhouse | pass | P 41 21 2 | P 4 2 2 | 0.03 | 1.001 | 0.99 | 1.20 | +17.2% | 85.7 | 22.2 | 4.8% | 2.7% | 1.000 | 30.0 | 28.3 | - | 0.271 | 0.100 | 0.903 | 0.287 | 0.275 | 0.177 | 1.621 | 9.770 | - | - | - | - | ACCEPTED | 9 | P 41 21 2 vs reference P 4 2 2 (screws not judged against XDS); labelled P 43 21 2 from the model |
| lyso_x10sa_90deg_1 | inhouse | pass | P 41 21 2 | P 41 21 2 | 0.12 | 0.998 | 1.82 | 1.97 | +7.2% | 99.8 | 6.4 | 17.6% | 4.6% | 0.998 | 20.6 | 20.8 | - | 0.380 | 0.095 | 0.840 | 0.369 | 0.386 | 0.177 | 2.083 | 0.340 | - | - | - | - | ACCEPTED | 7 | labelled P 43 21 2 from the model |
| lyso_x10sa_90deg_2 | inhouse | pass | P 41 21 2 | P 41 21 2 | 0.16 | 0.997 | 1.85 | 1.97 | +6.2% | 99.8 | 6.4 | 17.0% | 4.7% | 0.998 | 19.1 | 18.1 | - | 0.380 | 0.104 | 0.842 | 0.376 | 0.386 | 0.177 | 2.119 | 0.580 | - | - | - | - | ACCEPTED | 7 | labelled P 43 21 2 from the model |
| lyso_x10sa_strong | inhouse | pass | P 41 21 2 | P 41 21 2 | 0.65 | 0.981 | 1.34 | 1.24 | -8.3% | 99.2 | 19.0 | 15.1% | 9.9% | 0.996 | 5.7 | 8.6 | - | 0.379 | 0.187 | 0.856 | 0.366 | 0.382 | 0.177 | 2.064 | 1.540 | - | - | - | - | ACCEPTED | 28 | labelled P 43 21 2 from the model |
| myob_x06da | inhouse | pass | P 1 21 1 | P 1 21 1 | 0.13 | 1.002 | 1.24 | 1.42 | +12.6% | 99.7 | 6.7 | 17.0% | 4.3% | 0.998 | 22.8 | 7.6 | - | 0.229 | 0.115 | 0.952 | 0.236 | 0.237 | 0.218 | 1.081 | 3.500 | - | - | - | - | ACCEPTED | 9 |  |
| myob_x06da_powder_1 | inhouse | pass | P 1 21 1 | P 1 21 1 | 0.32 | 0.995 | 1.71 | 1.50 | -14.0% | 99.7 | 5.8 | 87.2% | 20.1% | 0.843 | 2.6 | 5.5 | - | 0.500 | 0.169 | 0.266 | 0.524 | 0.500 | 0.218 | 2.404 | 0.880 | - | - | - | - | ACCEPTED | 11 |  |
| myob_x06da_powder_2 | inhouse | pass | P 1 21 1 | P 1 21 1 | 0.45 | 0.996 | 1.54 | 0.99 | -55.2% | 99.6 | 5.5 | 107.5% | 24.5% | 0.910 | 3.3 | 2.2 | - | 0.462 | 0.164 | 0.095 | 0.485 | 0.470 | 0.218 | 2.226 | 0.910 | - | - | - | - | ACCEPTED | 14 |  |
| myob_x06da_sparse | inhouse | pass | P 1 2 1 | P 1 21 1 | 0.41 | 0.995 | 1.80 | 2.00 | +10.1% | 99.6 | 5.4 | 36.5% | 13.0% | 0.941 | 5.6 | 5.5 | - | 0.327 | 0.069 | 0.810 | 0.351 | 0.327 | 0.218 | 1.611 | 0.840 | - | - | - | - | ACCEPTED | 14 | P 1 2 1 vs reference P 1 21 1 (screws not judged against XDS) |
| myob_x06da_split | inhouse | pass | P 1 21 1 | P 1 21 1 | 0.20 | 0.997 | 1.79 | 1.51 | -19.2% | 99.7 | 5.8 | 102.7% | 20.9% | 0.583 | 2.6 | 12.4 | - | 0.421 | 0.154 | 0.256 | 0.421 | 0.430 | 0.218 | 1.933 | 0.120 | - | - | - | - | ACCEPTED | 11 |  |
| myob_x10sa | inhouse | pass | P 1 21 1 | P 1 21 1 | 0.30 | 1.005 | 1.55 | 1.74 | +10.8% | 97.5 | 5.6 | 17.0% | 7.7% | 0.996 | 11.0 | 5.2 | - | 0.242 | 0.042 | 0.935 | 0.247 | 0.244 | 0.218 | 1.131 | 2.040 | - | - | - | - | ACCEPTED | 10 |  |
| nothing_1 | inhouse | pass | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | 13 | no lattice reported, as expected |
| nothing_2 | inhouse | pass | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | - | 12 | no lattice reported, as expected |
| thau_bl1a_3p8keV | inhouse | pass | P 41 21 2 | P 4 2 2 | 0.06 | 0.998 | 3.02 | 3.10 | +2.7% | 88.8 | 15.5 | 7.0% | 5.8% | 0.998 | 31.4 | 30.8 | - | 0.185 | 0.030 | 0.935 | 0.188 | 0.186 | 0.151 | 1.240 | 8.940 | - | - | - | - | ACCEPTED | 7 | P 41 21 2 vs reference P 4 2 2 (screws not judged against XDS) |
| thau_bl1a_4p6keV | inhouse | pass | P 41 21 2 | P 4 2 2 | 0.06 | 0.998 | 2.47 | 2.53 | +2.5% | 88.4 | 15.8 | 6.9% | 5.3% | 0.999 | 34.3 | 35.6 | - | 0.183 | 0.028 | 0.943 | 0.175 | 0.185 | 0.151 | 1.156 | 8.590 | - | - | - | - | ACCEPTED | 6 | P 41 21 2 vs reference P 4 2 2 (screws not judged against XDS) |
| thau_bl1a_6p5keV | inhouse | pass | P 41 21 2 | P 4 2 2 | 0.03 | 0.999 | 1.74 | 1.78 | +2.5% | 88.6 | 16.1 | 7.5% | 4.7% | 0.999 | 42.7 | 34.5 | - | 0.191 | 0.050 | 0.953 | 0.183 | 0.194 | 0.151 | 1.208 | 6.730 | - | - | - | - | ACCEPTED | 7 | P 41 21 2 vs reference P 4 2 2 (screws not judged against XDS) |
| thau_micromax_pink | inhouse | pass | P 41 21 2 | P 41 21 2 | 0.21 | 0.995 | 1.24 | 1.40 | +11.8% | 94.0 | 13.7 | 8.8% | 5.1% | 0.999 | 15.7 | 21.2 | - | 0.190 | 0.182 | 0.963 | 0.207 | 0.209 | 0.151 | 1.370 | 3.900 | - | - | - | - | ACCEPTED | 10 |  |
| thau_x10sa_0p1deg | inhouse | pass | P 41 21 2 | P 41 21 2 | 0.22 | 0.993 | 1.89 | 2.20 | +13.8% | 85.6 | 17.2 | 14.5% | 7.2% | 0.998 | 10.8 | 9.2 | - | 0.238 | 0.034 | 0.938 | 0.237 | 0.241 | 0.151 | 1.566 | 1.290 | - | - | - | - | ACCEPTED | 13 |  |
| thau_x10sa_16keV | inhouse | pass | P 41 21 2 | P 41 21 2 | 0.02 | 1.000 | 1.22 | 1.30 | +6.3% | 82.5 | 17.6 | 7.1% | 2.9% | 1.000 | 52.1 | 44.5 | - | 0.228 | 0.122 | 0.942 | 0.231 | 0.235 | 0.151 | 1.526 | 2.390 | - | - | - | - | ACCEPTED | 12 |  |
| thau_x10sa_injection | inhouse | pass | P 41 21 2 | P 41 21 2 | 0.02 | 1.000 | 1.26 | 1.28 | +1.6% | 82.5 | 19.0 | 3.9% | 2.6% | 1.000 | 32.9 | 36.2 | - | 0.228 | 0.039 | 0.939 | 0.224 | 0.229 | 0.151 | 1.477 | 9.630 | - | - | - | - | ACCEPTED | 17 |  |
| yag_x10sa_20keV | inhouse | pass | I a -3 d | I a -3 d | 0.03 | 0.999 | 0.66 | 0.68 | +2.4% | 96.2 | 34.9 | 40.1% | 44.7% | 0.655 | 2.9 | 3.2 | - | - | - | - | - | - | - | - | - | - | - | - | - | - | 13 |  |

## Delta vs baseline 20261022-2256_6f6f69_rc178-6f6f69-full-refmac

Baseline rugnux 1.0.0-rc.178. Pass rates on the sets both runs have:

| arm | common sets | baseline | this run |
|:--|--:|:--|:--|
| open | 207 | 197/202 (98%) | 197/202 (98%) |
| inhouse | 48 | 48/48 (100%) | 48/48 (100%) |

Rows whose result moved beyond noise (thresholds in report.py NOISE; confirm with `compare --rerun-changed` before believing a single-set change):

| set | arm | verdict | space group | d_min | ISa | R_meas | CC1/2 | cell dev % | R_model (shell-scaled) | R_free | radial misfit | anom. sigma | ref-range R_meas | ref-range low-res R_meas | SHELXL R1 | SHELXL wR2 | SHELXL GooF | SHELXL EXTI | time s | beyond noise |
|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|:--|
| myob_x06da_sparse | inhouse | pass | P 1 21 1 -> P 1 2 1 | 1.79 -> 1.80 | 5.2 -> 5.6 | 40.0% -> 36.5% | 0.952 -> 0.941 | 0.41 | 0.416 -> 0.327 | 0.410 -> 0.351 | 0.15 -> 0.07 | 0.95 -> 0.84 | 33.3% -> 30.3% | 13.0% -> 12.4% | - | - | - | - | 13 -> 14 | space group, isa, r_meas, cc_half, rmodel_shell_scaled, radial_misfit, rfree, anom_sigma, refres_r_meas |
| myob_x06da_split | inhouse | pass | P 1 21 1 | 1.80 -> 1.79 | 2.6 | 102.7% | 0.581 -> 0.583 | 0.20 | 0.421 | 0.422 -> 0.421 | 0.15 | 0.11 -> 0.12 | 102.7% | 24.2% | - | - | - | - | 10 -> 11 | anom_sigma |
| 3mc4 | open | pass | R 3:H | 1.73 | 12.2 -> 11.6 | 11.7% -> 11.2% | 0.996 | 0.13 | 0.251 -> 0.250 | 0.254 -> 0.253 | 0.09 | 1.15 -> 1.26 | - | - | - | - | - | - | 5 | anom_sigma |
| 3meb | open | pass | P 1 21 1 | 1.64 -> 1.63 | 12.6 -> 12.4 | 20.5% -> 18.8% | 0.984 -> 0.985 | 0.92 -> 0.91 | 0.234 -> 0.232 | 0.238 -> 0.237 | 0.14 -> 0.16 | -0.56 -> -0.43 | - | - | - | - | - | - | 6 -> 7 | r_meas, anom_sigma |
| 3r6o | open | pass | I 41 | 1.66 -> 1.67 | 7.7 -> 8.4 | 14.5% -> 13.0% | 0.993 -> 0.995 | 0.50 -> 0.44 | 0.267 -> 0.262 | 0.271 -> 0.257 | 0.17 -> 0.08 | 0.86 -> 1.61 | - | - | - | - | - | - | 5 | isa, r_meas, radial_misfit, rfree, anom_sigma |
| 5ky6 | open | unscored | P 1 2 1 | 1.50 | 6.9 | 18.7% | 0.987 | 1.03 | 0.244 -> 0.245 | 0.263 -> 0.262 | 0.17 | 0.68 -> 0.63 | - | - | - | - | - | - | 14 -> 15 | anom_sigma |
| 5uth | open | pass | P 31 2 1 | 1.72 | 10.1 -> 10.8 | 11.8% -> 10.2% | 0.998 | 0.23 | 0.190 -> 0.179 | 0.210 -> 0.194 | 0.20 -> 0.14 | 3.52 -> 3.95 | - | - | - | - | - | - | 4 -> 5 | isa, r_meas, rmodel_shell_scaled, radial_misfit, rfree, anom_sigma |
| 5vml | open | pass | P 42 21 2 | 1.53 | 9.0 -> 10.5 | 12.0% -> 10.0% | 0.996 -> 0.998 | 0.25 -> 0.05 | 0.155 -> 0.154 | 0.167 -> 0.170 | 0.15 -> 0.18 | 5.25 -> 5.53 | - | - | - | - | - | - | 6 -> 5 | isa, r_meas, anom_sigma |
| 6jgj | open | pass | P 21 21 21 | 0.65 | 15.1 -> 11.5 | 7.4% -> 8.2% | 0.999 | 0.37 | 0.163 -> 0.153 | 0.167 -> 0.157 | 0.05 -> 0.08 | 2.58 -> 2.37 | - | - | - | - | - | - | 25 -> 26 | isa, r_meas, rmodel_shell_scaled, rfree, anom_sigma |
| 6v2r | open | pass | P 41 21 2 | 1.38 | 30.0 -> 26.4 | 4.7% -> 4.9% | 1.000 | 0.03 | 0.204 | 0.212 | 0.23 | 13.20 -> 12.92 | - | - | - | - | - | - | 6 -> 7 | isa |
| 6ze4 | open | pass | P 21 21 21 | 1.29 | 10.5 -> 10.9 | 20.5% -> 19.9% | 0.988 -> 0.981 | 0.48 -> 0.49 | 0.222 -> 0.219 | 0.226 -> 0.223 | 0.06 | 1.73 -> 1.70 | - | - | - | - | - | - | 27 -> 28 | cc_half |
| 7bgu | open | pass | P 1 | 2.32 -> 2.38 | 16.0 -> 18.6 | 10.8% -> 10.3% | 0.942 -> 0.985 | 0.12 | 0.254 -> 0.218 | 0.266 -> 0.225 | 0.09 -> 0.10 | -0.35 | - | - | - | - | - | - | 6 -> 7 | d_min, isa, r_meas, cc_half, completeness, rmodel_shell_scaled, rfree |
| 8agq | open | pass | C 1 2 1 | 0.97 -> 0.95 | 14.1 -> 14.6 | 9.2% | 0.999 | 0.34 -> 0.07 | 0.182 -> 0.135 | 0.207 -> 0.159 | 0.22 -> 0.18 | 6.53 -> 5.97 | - | - | - | - | - | - | 11 -> 20 | d_min, completeness, cell_dev_pct, rmodel_shell_scaled, rfree, anom_sigma |
| 8c3e | open | unscored | P 3 2 1 | 1.78 -> 1.68 | 7.0 -> 5.7 | 29.7% -> 28.8% | 0.964 -> 0.966 | 0.24 | 0.356 -> 0.357 | 0.391 -> 0.365 | 0.25 -> 0.08 | 0.66 -> 1.18 | - | - | - | - | - | - | 3 -> 2 | d_min, isa, completeness, radial_misfit, rfree, anom_sigma |
| 8qq7 | open | pass | P 62 2 2 | 3.15 -> 3.21 | 6.0 | 20.0% -> 19.5% | 0.998 | 0.61 | 0.399 -> 0.388 | 0.402 -> 0.396 | 0.38 -> 0.30 | 0.65 -> 0.62 | - | - | - | - | - | - | 7 | rmodel_shell_scaled, radial_misfit, rfree |
| 9fhc | open | pass | I 2 3 | 1.89 -> 1.90 | 11.9 -> 10.8 | 16.7% -> 19.3% | 0.999 -> 0.998 | 0.27 | 0.239 -> 0.238 | 0.246 -> 0.247 | 0.10 -> 0.11 | 1.36 -> 1.38 | - | - | - | - | - | - | 26 | isa, r_meas |
