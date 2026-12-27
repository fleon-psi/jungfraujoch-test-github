# Rugnux still battery - 20261024-0737_fac2a1_still-rc179-final

- binary: rugnux 1.0.0-rc.179 (git fac2a1), ?
- host: mpc2898.psi.ch; AMD Ryzen 9 5950X 16-Core Processor, 32 threads, 125 GiB; GPUs: NVIDIA GeForce RTX 5080
- start 2026-10-24T07:37:08, end 2026-10-24T08:10:54; subset: all sets
- R_free rugnux: the deposited model against our merge, not refined (REFMAC's first cycle, bulk solvent and anisotropic scale, the deposition's free set, the common reflections at the lower of the two resolutions; model_check.py); R_free deposition: the same protocol on the deposited data, the target; R_free published: the entry's own value, for information; difference: ours minus the deposition's; quality: win where ours is lower by more than 0.01, draw within 0.01, loss otherwise. Time: wall clock of the rugnux command (to model validation); I/O floor: input bytes / 5.0 GB/s; page cache: share of the input already in memory when the run started.

| facility | beamline | detector | dataset | PDB | images | images (deposition) | indexed % | d_min | R_split | R_free rugnux | R_free deposition | R_free published | difference | quality | time s | ms/image | I/O floor s | page cache |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SACLA | BL2 | MPCCD (8 panels, 50 um) | sacla243 | 31JT | 52,151 | 52,151 | 99.3 | 1.401 | 5.6% | 0.186 | 0.208 | 0.194 | -0.022 | win | 194.9 | 3.74 | 43.5 | cold |
| SACLA | BL2 | MPCCD (8 panels, 50 um) | sacla237 | 9S06 | 10,789 | - | 99.9 | 2.34 | 12.8% | 0.222 | 0.217 | 0.219 | +0.005 | draw | 64.1 | 5.94 | 9.6 | cold |
| SACLA | BL2 | MPCCD (8 panels, 50 um) | sacla236 | 9V3D | 16,083 | 16,083 | 93.4 | 1.594 | 6.5% | 0.199 | 0.237 | 0.225 | -0.038 | win | 74.4 | 4.62 | 13.4 | cold |
| PAL-XFEL | NCI | Rayonix MX225-HS (4x4 binned, 156 um) | pal86 | 6IG7 | 46,900 | - | 61.3 | 1.423 | 14.2% | 0.202 | 0.213 | 0.202 | -0.010 | win | 113.7 | 2.42 | 22.2 | cold |
| PAL-XFEL | NCI | Rayonix MX225-HS (4x4 binned, 156 um) | pal90 | 6IRK | 79,805 | - | 67.2 | 1.529 | 22.9% | 0.198 | 0.238 | 0.203 | -0.040 | win | 155.2 | 1.94 | 33.9 | cold |
| LCLS | MFX | Rayonix MX340-HS (4x4 binned, 177 um) | lcls222 | 8TDQ | 8,534 | - | 56.5 | 1.653 | 23.1% | 0.204 | 0.205 | 0.201 | -0.002 | draw | 32.7 | 3.84 | 14.5 | cold |
| LCLS | MFX | Rayonix MX340-HS (4x4 binned, 177 um) | lcls242_s | 9O4S | 82,388 | - | 33.0 | 1.806 | 11.5% | 0.241 | 0.253 | 0.210 | -0.012 | win | 170.2 | 2.07 | 121.9 | cold |
| LCLS | MFX | Rayonix MX340-HS (4x4 binned, 177 um) | lcls242_t | 9O4T | 82,388 | - | 30.0 | 2.25 | 30.9% | 0.289 | 0.263 | 0.235 | +0.027 | loss | 157.7 | 1.91 | 121.9 | cold |
| European XFEL | SPB/SFX | AGIPD 1M (200 um) | euxfel83 | 6GTH | 14,445 | 14,445 | 93.9 | 1.574 | 24.0% | 0.217 | 0.220 | 0.210 | -0.003 | draw | 35.8 | 2.48 | 4.9 | cold |
| European XFEL | SPB/SFX | AGIPD 1M (200 um) | euxfel152 | 6U57 | 33,528 | 37,006 | 66.4 | 2.425 | 12.8% | 0.252 | 0.244 | 0.249 | +0.008 | draw | 42.0 | 1.25 | 11.3 | cold |
| SwissFEL | Alvra | JUNGFRAU 16M (75 um) | alvra103 | 6S0L | 11,910 | 199,136 | 100.0 | 2.497 | 10.8% | 0.257 | 0.264 | 0.220 | -0.007 | draw | 435.2 | 36.54 | 161.4 | cold |
| SwissFEL | Alvra | JUNGFRAU 16M (75 um) | alvra103_int16 | 6S0L | 53,734 | 199,136 | 100.0 | 2.448 | 6.0% | 0.253 | 0.264 | 0.220 | -0.011 | win | 85.7 | 1.6 | 36.8 | cold |
| SwissFEL | Alvra | JUNGFRAU 4M (75 um) | alvra213 | 8BKH | 28,428 | - | 98.6 | 1.272 | 17.2% | 0.211 | 0.227 | 0.227 | -0.016 | win | 236.5 | 8.32 | 96.3 | cold |
| SwissFEL | Alvra | JUNGFRAU 4M (75 um) | alvra213_int16 | 8BKH | 28,428 | - | 98.6 | 1.261 | 17.5% | 0.212 | 0.227 | 0.227 | -0.015 | win | 41.9 | 1.47 | 9.7 | cold |

## Commands

- `sacla243`: `rugnux -o p --no-export-unmerged -C 39.36,79.16,145.40,90,90,90 -S P 2 21 21 --model 31jt.pdb <data>/sacla_243/raw_all/run*.h5`
- `sacla237`: `rugnux -o p --no-export-unmerged -C 64.80,71.09,207.26,90,90,90 -S P212121 --model 9s06.pdb <data>/sacla_237/raw/run13063[7-9]-*.h5 <data>/sacla_237/raw/run13064[0-2]-*.h5`
- `sacla236`: `rugnux -o p --no-export-unmerged -C 79.45,79.45,38.15,90,90,90 -S P43212 --model 9v3d.pdb <data>/sacla_236/raw/run157*.h5`
- `pal86`: `rugnux -o p --no-export-unmerged -C 92.663,92.663,128.591,90,90,120 -S P6122 --model 6ig7.pdb <data>/pal_86/raw/*.cxi <data>/pal_86/raw_more/*.cxi`
- `pal90`: `rugnux -o p --no-export-unmerged -C 93.050,99.000,101.920,90,90,90 -S I222 --model 6irk.pdb <data>/pal_90/raw/*.cxi`
- `lcls222`: `rugnux -o p --no-export-unmerged -C 78.616,78.616,265.275,90,90,120 -S P6522 --model 8tdq.pdb <data>/lcls_222/xtc/*.xtc <data>/lcls_222/xtc_more/*.xtc`
- `lcls242_s`: `rugnux -o p --no-export-unmerged --wavelength 1.294 -C 92.044,93.019,49.014,90,92.69,90 -S P21 --model 9o4s.pdb <data>/lcls_242/xtc/*.xtc <data>/lcls_242/xtc_more/*.xtc`
- `lcls242_t`: `rugnux -o p --no-export-unmerged --wavelength 1.294 -C 96.031,94.536,50.529,90,91.18,90 -S P21 --model 9o4t.pdb <data>/lcls_242/xtc/*.xtc <data>/lcls_242/xtc_more/*.xtc`
- `euxfel83`: `rugnux -o p --no-export-unmerged --crystfel-geometry <data>/euxfel_83/ref/agipd_mar18_v10.geom --wavelength 1.3332 -C 41.84,41.84,233.28,90,90,120 -S P3221 --model 6gth.pdb <data>/euxfel_83/raw/*.cxi`
- `euxfel152`: `rugnux -o p --no-export-unmerged --crystfel-geometry <data>/euxfel_152/ref/kdo_embedded.geom --wavelength 1.3332 -C 118,118,118,90,90,90 -S I23 --model 6u57.pdb <data>/euxfel_152/raw/*.cxi`
- `alvra103`: `rugnux -o p --no-export-unmerged --crystfel-geometry <data>/swissfel_103/ref/jf-16M_mask.geom --wavelength 2.7130 -C 40.34,180.66,143.05,90,90,90 -S C2221 --model 6s0l.pdb <data>/swissfel_103/raw/run*.JF06T32V01.h5`
- `alvra103_int16`: `rugnux -o p --no-export-unmerged --crystfel-geometry <data>/swissfel_103/ref/jf-16M_mask.geom --wavelength 2.7130 -C 40.34,180.66,143.05,90,90,90 -S C2221 --model 6s0l.pdb <data>/swissfel_103/conv/run*_int16.h5`
- `alvra213`: `rugnux -o p --no-export-unmerged --crystfel-geometry <data>/swissfel_213/ref/mbco_march_mask.geom --wavelength 1.0300 -C 64.1,28.8,35.8,90,106.9,90 -S P21 --model 8bkh.pdb <data>/swissfel_213/raw/march_dark_MbCO_II-March-06/data/dark/run_*.JF06T08V01.h5`
- `alvra213_int16`: `rugnux -o p --no-export-unmerged --crystfel-geometry <data>/swissfel_213/ref/mbco_march_mask.geom --wavelength 1.0300 -C 64.1,28.8,35.8,90,106.9,90 -S P21 --model 8bkh.pdb <data>/swissfel_213/conv/march_dark_MbCO_II-March-06/data/dark/run_*_int16.h5`
