# Rugnux on XFEL serial data - 2026-10-24, rc179 final

One rugnux binary, built from rc179 fac2a1742, CUDA, `-march=x86-64-v3`. Workstation: AMD Ryzen 9 5950X
(16 cores / 32 threads, 125 GiB), NVIDIA RTX 5080, NVMe SSD. Run with `tools/battery/still_battery.py run
--cold`: every set read cold from disk (its input evicted from the page cache first), one set at a time,
nothing else running. Scoring with REFMAC 5.8.0431 (CCP4 9.0.014).

- **Input**: each set is given the deposition's cell and space group (`-C`/`-S`) and nothing about the
  geometry or the detector's response: no detector distance, gain or polarisation - rugnux finds them
  from the data. The only other arguments left are a module geometry file where the data file has none
  (EuXFEL, Alvra) and the wavelength where the file states none or a different one (EuXFEL, Alvra,
  LCLS 242). The commands are in report.md.
- **Time**: wall clock of the whole rugnux command, raw frames to merged MTZ, model placement and map
  coefficients; **rate** = images / time, start-up included.
- **R_free**: REFMAC on the deposited model as deposited, NOT refined (first rigid-body cycle before any
  shift: bulk solvent and anisotropic scale only), the deposition's free set, the reflections both data
  sets share, at the lower of the two resolutions. "ours" uses our merge, "deposited SFs" the deposited
  structure factors through the same protocol. **d_min ours** is rugnux's own cut (CC1/2),
  **deposited** the deposition's high-resolution limit. Win / loss = more than 0.01 apart; draw
  otherwise.

| dataset (CXIDB) | facility, detector | images used | images behind the deposition | d_min ours / deposited (A) | time | rate | R_free ours | R_free deposited SFs | difference | |
|---|---|---|---|---|---|---|---|---|---|---|
| SACLA 243 | SACLA BL2, MPCCD | 52,151 | 52,151 | 1.40 / 1.63 | 195 s | 268 Hz | 0.186 | 0.208 | -0.022 | win |
| SACLA 237 (dark) | SACLA BL2, MPCCD | 10,789 | ~600,000 hits | 2.34 / 2.05 | 64 s | 168 Hz | 0.222 | 0.217 | +0.005 | draw |
| SACLA 236 | SACLA BL2, MPCCD | 16,083 | 16,083 | 1.59 / 1.68 | 74 s | 216 Hz | 0.199 | 0.237 | -0.038 | win |
| PAL 86 | PAL-XFEL NCI, Rayonix MX225-HS | 46,900 | whole entry (one truncated file left out) | 1.42 / 1.80 | 114 s | 412 Hz | 0.202 | 0.213 | -0.010 | win |
| PAL 90 | PAL-XFEL NCI, Rayonix MX225-HS | 79,805 | 79,805 hits (29,157 indexed) | 1.53 / 1.75 | 155 s | 514 Hz | 0.198 | 0.238 | -0.040 | win |
| LCLS 222 | LCLS MFX, Rayonix MX340-HS | 8,534 | runs 165-168 (we use 165) | 1.65 / 1.65 | 33 s | 261 Hz | 0.204 | 0.206 | -0.002 | draw |
| LCLS 242 form S | LCLS MFX, Rayonix MX340-HS | 82,388 | runs 256-310+ (we use 256-267) | 1.81 / 1.95 | 170 s | 484 Hz | 0.241 | 0.253 | -0.012 | win |
| LCLS 242 form T | LCLS MFX, Rayonix MX340-HS | 82,388 | same | 2.25 / 1.95 | 158 s | 522 Hz | 0.289 | 0.263 | +0.027 | loss |
| EuXFEL 83 | EuXFEL SPB/SFX, AGIPD 1M | 14,445 | 14,445 | 1.57 / 1.69 | 36 s | 403 Hz | 0.217 | 0.220 | -0.003 | draw |
| EuXFEL 152 | EuXFEL SPB/SFX, AGIPD 1M | 33,528 | 37,006 | 2.42 / 2.80 | 42 s | 798 Hz | 0.252 | 0.244 | +0.008 | draw |
| Alvra 213 MbCO dark (int16) | SwissFEL Alvra, JUNGFRAU 4M | 28,428 | whole dark series | 1.26 / 1.35 | 42 s | 678 Hz | 0.213 | 0.227 | -0.015 | win |
| Alvra 103 A2A (int16) | SwissFEL Alvra, JUNGFRAU 16M | 53,734 | 199,136 indexed | 2.45 / 2.65 | 86 s | 627 Hz | 0.253 | 0.264 | -0.011 | win |

**7 wins, 4 draws, 1 loss** of 12, with no detector distance, gain or polarisation given to any set. The
twelve runs take 1,168 s together.

- The Alvra rows use int16 photon-count copies of the files. The original float32 files are in
  report.md as well: MbCO 0.211 (236 s, 120 Hz), A2A on a 11,910-image subset 0.257 (435 s); reading
  the float32 frames, not processing them, makes up the difference in time.
- LCLS 242 holds two crystal forms in the same runs. Form S, the major one, wins. Form T is a loss;
  frames of both forms enter the stills geometry fit, and separating the forms before it is open work.
- EuXFEL 152's frames carry an uncorrected baseline; its gain is read from the spacing of the photon
  peaks above it.
