# AGENTS.md

This file provides guidance to coding agents (Claude Code, Codex, ...) working in this repository.
`CLAUDE.md` only imports it.

## What this is

Jungfraujoch is the data-acquisition and analysis system for the PSI JUNGFRAU and EIGER X-ray
detectors. It receives detector data, runs it through an FPGA-accelerated pipeline (spot finding,
azimuthal/ROI integration, compression), streams images over ZeroMQ for writing to HDF5, and runs
crystallographic analysis (indexing, integration, scaling/merging). Authoritative documentation is in
`docs/` and on https://jungfraujoch.readthedocs.io. Every rugnux option is described in
`docs/RUGNUX_CLI.md` (the program's own usage shows only the modes and basic options): when changing
CLI behaviour, update the parser, that page and, for a basic option, the usage together.

## Skills

Procedures live in `.agents/skills/<name>/SKILL.md` (linked for Claude Code as `.claude/skills/<name>`).
Read the one that fits before starting: `run-battery`, `judge-battery-results`, `check-anomalous-signal`,
`bisect-rugnux-regression`, `prepare-worktree`, `fetch-ci-logs`, `write-changelog`, `add-per-image-scalar`,
`share-gpu`, `gpu-engine-parity`, `wait-for-background-jobs`, `run-agent-lanes`, `crosscheck-external-programs`,
`screenshot-frontend-viewer`, `add-battery-dataset`, `heldout-battery`. Site-specific paths (installs, locks, data and
scratch disks) are not in the skills; they come from the site's local notes and the battery site config.
A rule in this file wins over a skill.

## Build

Out-of-source CMake, C++20. spdlog, zstd, HDF5, slsDetectorPackage, Catch2, cpp-httplib, libzmq,
libtiff, Ceres (with abseil), zlib-ng and Eigen are fetched with `FetchContent` and statically linked:
the **first configure needs network access** and is slow. The fast-feedback indexer (FFBIDX) is
vendored in `image_analysis/indexing/fast-feedback-indexer/`. **No library has to come from the host.**
zlib-ng (zlib-compat) is *built during the configure* into a build-tree prefix and found via
`ZLIB_ROOT`; Eigen's headers are fetched and a generated `Eigen3Config.cmake` in the build tree is what
every `find_package(Eigen3)` resolves (ours, Ceres', ffbidx'). `-DZLIB_ROOT=` / `-DEigen3_DIR=` use a
host copy instead. JPEG uses the vendored `stb_image_write` (`preview/stb/`); Mbed TLS (viewer HTTPS)
is fetched only for viewer builds.

**Never turn Eigen or ZLIB into `FetchContent ... OVERRIDE_FIND_PACKAGE`.** It segfaults the CMake
bundled with Visual Studio (~1 in 3 fresh configures, 100% with Ceres CUDA on) in FetchContent's
variable-stack cleanup; ZLIB's consumers (HDF5, libtiff, cpp-httplib) call `find_package(ZLIB)` inside
their own `FetchContent_MakeAvailable`, the exact faulting pattern. See the note in `CMakeLists.txt`.

```
mkdir build && cd build
cmake -DCMAKE_BUILD_TYPE=Release ..
make -j$(nproc) jfjoch_broker      # the main service; build other targets by name
```

Key CMake options:
- `JFJOCH_USE_CUDA` (ON) - GPU path, CUDA >= 12.8 (older is warned about and ignored); gives the
  `ffbidx` and `fft` GPU indexers. Without it: CPU `fftw` and `FFBIDXIndexerCPU` (always built). All CPU
  FFTs go through `common/CpuFFT` on gemmi's vendored pocketfft; FFTW is not a dependency; the
  `fftw` name is kept for compatibility. Missing CUDA is not an error (nvcc is searched on `PATH`,
  `CUDA_PATH`, `CUDA_HOME`, `CUDA_ROOT`, `/usr/local/cuda`, `/opt/cuda`).
- `JFJOCH_WRITER_ONLY` (OFF) - only the HDF5 writer and the libraries it needs (detector control,
  image puller, reader, preview, `gemmi_gph`, XDS plugin).
- `JFJOCH_VIEWER_BUILD` (OFF) - also build the Qt6 `jfjoch_viewer`.
- `JFJOCH_VIEWER_ONLY` (OFF on Linux, **forced ON on Windows/macOS**) - only `jfjoch_viewer`, `rugnux`,
  the XDS plugin (Linux) and their libraries; no receiver, FPGA, detector control, `jfjoch_test`,
  frontend (broker API library, `tools/`, `jfjoch_portable_test` still built). `cpack` writes one
  archive per program (Linux `.tgz`; macOS viewer `.dmg` + rugnux `.tgz`; Windows viewer NSIS
  installer + rugnux `.zip`).
- `JFJOCH_RUGNUX_ONLY` (OFF) - only `rugnux` and its libraries (no Qt); overrides `JFJOCH_VIEWER_ONLY`
  (whose forcing applies only when this is off). Used by the aarch64 cross build.
- `JFJOCH_CUDA_ARCHITECTURES` (empty = built-in set 75 80 86 89 90 100 120, +70 on CUDA 12, +121
  from 12.9).
- `JFJOCH_MACOS_SIGNING_IDENTITY` (empty = ad-hoc) - SHA-1 of the Developer ID cert for the viewer.
- `JFJOCH_INSTALL_DRIVER_SOURCE` (OFF) - install the PCIe driver source for DKMS/RPM.

**`-march` and LTO are deliberately not set in CMakeLists**, so a site picks its own. CI passes them
(`.gitea/workflows/build_and_test.yml`): x86-64 Linux gets `-march=x86-64-v3 -flto=auto`, the aarch64
cross build neither, MSVC `/arch:AVX`. LTO stays CI-only (~1.5% wall clock, ~3x incremental rebuild).
**When profiling CPU-side code, pass the CI `-march`**: a plain Release build is a baseline binary and
its CPU/Eigen phases (first-pass indexing, scaling/merging) run ~26% slower, with misleading hot spots
(e.g. Eigen `round` falls back to libm below SSE4.1):

```
cmake -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS="-march=x86-64-v3" -DCMAKE_C_FLAGS="-march=x86-64-v3" ..
```

`make frontend` (npm ci, build, licence/Redoc/Sphinx bundling) and `make rugnux_docs` (Python >= 3.10,
Sphinx in its own venv) are never part of the default build; `make install` copies whatever already
sits in `frontend/dist/` and the rendered docs.

## Test

Catch2, `tests/jfjoch_test`; the cases that need a CUDA card are in `jfjoch_gpu_test` (`docs/TESTS.md`).
`jfjoch_portable_test` is the `[portable]` subset, built in
every configuration by name (`EXCLUDE_FROM_ALL`), run by the macOS/Windows CI jobs (macOS also runs its
`[Metal]` cases).

```
make -j$(nproc) jfjoch_test
cd tests
./jfjoch_test "<test name>"   # exact TEST_CASE name; also "Prefix*", "[tag]", -r junit -o report.xml
```

**Never run the whole suite** (`./jfjoch_test` with no filter): far too slow locally, and CI runs it on
every push. Run only the cases/tags covering your change; a bare run is justified only for a genuinely
sweeping change. Likewise run the battery only when a change plausibly moves merged results.

`make jfjoch_hdf5_test` builds the HDF5 write benchmark (`build/tools/jfjoch_hdf5_test`, not in the
portable modes); CI uses it to produce files that DIALS reads in every NXmx layout. CrystFEL fixtures in `tests/crystfel` are run by hand.
`jfjoch_hdf5_enospc_test` + the `enospc_shim` module test out-of-space handling.

No lint config exists; follow the code's conventions: namespaces lower_case, classes CamelCase, global
constants UPPER_CASE.

`tests/e2e/broker/run.sh <jfjoch_broker> [<jfjoch_writer>] [pytest options]` tests the real broker over HTTP
(pytest, the generated Python client, the mock card; `docs/TESTS.md`). A new API operation or setting needs a
test there: the suite fails without one.

### Battery

`tools/battery/battery.py` is the one canonical way to validate rugnux on rotation datasets (open arm:
public PDB depositions vs the deposition; inhouse: standard crystals + no-crystal controls vs XDS;
private: local-only). `tools/battery/README.md` is the guide (data layout, site config, results schema,
report, protocol, further subcommands); the `run-battery` and `judge-battery-results` skills are the
short path through it. Do not write or revive ad-hoc runner scripts.

Each set runs **once**: `rugnux --model <deposited coordinates>` on the open arm (no `--model` where
there is none), `rugnux [-A] --report-resolution <ref d_min>,<XDS d_max>` on the XDS arms (`-A` where
XDS was anomalous). Neither option changes processing, so a row carries both rugnux's own result and the
like-for-like REFRES_* numbers vs XDS (where rugnux's cut is coarser, completeness there is coverage, not
quality). Open-arm space groups are scored on the data's own determination, not a model-adopted hand;
`--model` R-free is a placement-only trend number. The REFMAC check is opt-in (`--model-check`).

- **Never start a full battery run (no `--only`/`--tier`) without the owner's go-ahead.**
- Judge a change against a **persisted baseline run** (site config `baseline`) with `compare`, never
  against numbers remembered from an earlier session.
- `battery.py e2e` is the end-to-end test CI runs on every push: one public set through the whole program,
  every result held to a value in `tools/battery/e2e.json`; `--set full` does the same for all images of that set
  with the commands of the documentation (`e2e_full.json`). When a change is meant to move results, run
  `battery.py e2e-bless RUN` and commit the diff with it; the `right` limits and tolerances are set by hand.
- The private arm's names, paths and values never enter the repository or a public report.
- **The held-out battery** (`docs/HELDOUT_TEST_DATA.md`) is kept apart from development by design:
  it measures only as long as nothing is tuned against it. It is run, rarely, and read only by the
  instance assigned to it. A development session does not run, poll, score or read it, neither
  directly nor through subagents or SSH, and does not ask for a subset to be rerun: it validates the
  whole list only. No per-dataset information reaches development: a serious problem reaches it only
  as a general brief, to be reproduced in simulation and fixed there. The assigned instance fixes
  nothing itself except format readers (`heldout-battery`).
- Explainable outliers stay in the battery, annotated in the manifest, never excluded. One or two
  regressed sets do not block a merge with a sound aggregate.

## Git

- **Never `git push`.** Commit when asked; pushing belongs to the maintainer and happens only when
  explicitly asked for. A push request covers only what it names.
- **Never stage review reports, work plans or investigation notes** - single-task material that goes
  stale (`docs/review/` is gitignored; anything under `docs/` would also be published by Sphinx). Same
  for build artefacts: `common/GitInfo.cpp` belongs in the binary dir; a source-tree copy is residue of
  an in-source configure.
- **Stage by explicit path.** `git add -A` / `git add .` sweeps both of the above
  in. Read `git status` before committing.
- **No sample names in branch names** either.
- **Every agent commit ends with a `Co-Authored-By:` line naming the model that wrote it** (as the
  harness supplies it). Never remove or rewrite one: these lines are the record of which model wrote
  what. A commit typed by a person carries none.

## CI

Gitea Actions on https://gitea.psi.ch/mx/Jungfraujoch (`.gitea/workflows/build_and_test.yml`), started
by every push. One job builds everything for x86-64 Linux; the package checks, unit tests and battery use its
artifacts, and one job at the end publishes a release. Most jobs run on PSI's shared runners; the unit tests and
the battery run on the server test box, so a push competes with server tests there. Logs
are readable without a token; the `fetch-ci-logs` skill has the routes and the error patterns.
**Not every red job is a regression**: PSI's firewall sometimes rejects a job's requests back to
gitea.psi.ch (the skill lists the signatures). Check the step passed on the same code earlier, then
re-run (needs a login); if it persists, give the support ID to PSI network support.

## Changelog

`docs/CHANGELOG.md` is written **for users**: what to expect from the new version. It does not replace
commit messages or developer notes.

- **When:** **once, just before the release branch is merged into main**, on the maintainer's request.
  Never add or edit it as part of a feature, fix or performance change - put that in the commit message.
- **Condensed:** a release is a handful of one-liners; fold connected changes into one entry.
- **What users get, stated as fact:** the capability or behaviour a user sees. No development story
  (what was tried or failed, how it was built); rationale, measurements and history go in commits.
- **General beats specific:** "Significantly faster processing of serial data", not the function, the
  reason and the percentage on one dataset.
- **Thank the users:** every release section opens with a one-line thank-you to them, as in 1.0.0.
- **No sample identities** (below).

## Design direction

Three standing preferences - **directional, not absolute**: they say which way to lean when a choice is
otherwise balanced, and may be argued against.

**Spend cycles to buy quality.** rugnux is fast enough that speed is not scarce: computation a
traditional pipeline would call wasteful (doing something twice, exploring a branch to discard,
measuring what usually only confirms an assumption) is worth proposing when it buys a stronger result.
Performance is a **budget**: ask what a slower design buys, not merely whether it is slower.

**Prefer hypotheses to thresholds.** Deciding early at a threshold has hurt this code repeatedly: a gate
calibrated on one population refuses another, and a decision taken before the evidence arrives cannot be
revisited. Where affordable, carry **several variants forward and decide late**.

**Autodetect - the target is `rugnux <file>` with nothing else.** The best answer must come out of a
bare invocation. A capability that works only when someone knows to switch it on has not solved the
problem; treat a required parameter as a defect to design out, not a feature to document.

## Code style

**Simple, readable code**: the smallest, most direct implementation a reader can verify at a glance.
Extra abstraction, speculative guards and clever-but-dense constructs are harmful, not polish; between a
tidy abstraction and a flat obvious version, pick the obvious one. This matters most in
`image_analysis/`, where readability is how the physics gets verified. **Do not add defensive or
unrequested code** (extra validation, rejection heuristics, "just in case" branches) without asking
first. Match the surrounding code's idiom, naming and comment density.

## Standing rules

- **Results:** reported statistics use their standard definitions; weighted or robust variants stay
  internal. Never weight CC1/2, R_split or R-free to hide bad data - remove the outliers instead.
  Refinement takes no decision on the free set. Never report a negative result of a test that did not run.
- **Build independence:** a scientific decision that flips between `-march` flags or build
  configurations is a defect to fix at the core, never to average or gate away.
- **User settings:** `-C` and `-S` are never dropped, overridden or replaced; refine them as a prior and
  warn loudly on disagreement. A wrong `-S` is the user's. The file's own cell is not trusted without
  `-C`. Without them, if the data want P1, P1 is the space group: a prior does not override the evidence.
  A badly wrong header distance is the user's to supply (`--detector-distance`), not an autodetect target.
- **Merging:** a sweep joins a multi-sweep merge or not - one sweep set for every output (IMEAN and
  anomalous). A true anomalous gain is worth minor regressions elsewhere.
- **Readers** decide by file contents, never by facility. Foreign XFEL geometry comes from the data file,
  CLI flags and rugnux's refinement (a CrystFEL `.geom` only for module layout, no `.expt`). CBF is read
  natively, never converted. No readers for unconverted raw JUNGFRAU data from other facilities.
- **Stills:** Lorentz/wedge and absorption corrections are rotation-only. Stills must finish on 10 M
  images (mx and `--mode scale`): slow is acceptable, failing is not; size limits are designed out,
  not refused. Live stills: geometry fixed by the pre-pass, unbiased (never hit-gated) frame sampling,
  hold-then-write, a cancelled collection still merges, end-of-run merge within 10 s per chip.
- **Integration:** the image loop stays independent per image; a cross-frame dependency is a design
  decision to ask about first.
- **Broker:** the rugnux library does no file I/O there; parsing and writing live in the callers.
  Receiver and puller code stays readable in the owner's hand-written style, with no test-only modes.
  TCP is the optimised stream; ZeroMQ is a compatibility layer (DECTRIS input excepted).
- **GPU memory:** no host spill; automatic CPU fallback only when the footprint clearly exceeds the
  card, decided up front. Never advise `--no-gpu` for an out-of-memory error.
- **Code:** no SIMD intrinsics - auto-vectorisable plain C++ or Eigen.
- **Other programs:** what we may read, use and take from them is in "Other programs" under
  Licences and academic credit.
- **Warnings** are prompts to check, so thresholds stay low; a beam centre in a module gap is normal.
- **Docs** in plain human style with plain headings; "Rugnux" capitalised for the software, `rugnux`
  for the command; "master file" only for HDF5.
- **Judging fixes:** diagnose with evidence before trying fixes; a fix is judged by how many sets it
  improves, never by rescuing one; ribosome sets are stress tests, never tuning targets; a resolution
  cut stays generous (truncation is irreversible).
- **Reports:** short top-3 selections, not long lists; estimates in agent hours.

## No sample identities in the repository

**Hard rule: never put sample names or sample-specific measured values into source, comments, docs,
commit messages or test fixtures.** Datasets belong to users and may be confidential or embargoed.

- **Forbidden:** sample/dataset names or internal codes (protein name, beamline dataset ID, run label),
  and above all **measured unit-cell parameters tied to a real sample**.
- **Fine:** crystallographic descriptors - space group / Laue class, centering, twinning, "a crystal
  whose true axis is reported as its 3x harmonic", pseudo-symmetry. Describe the situation, not the
  specimen.
- **Exception - standard test proteins:** lysozyme (HEWL), thaumatin, insulin, cytochrome C and
  myoglobin may be named with their well-known reference cells (e.g. lysozyme ~79/79/38, P4₃2₁2) in
  tests, docs, comments and the in-house battery manifest, as may the XDS-derived reference values of
  our own in-house measurements of them and the in-house no-crystal controls. So may the in-house
  small-molecule standards of `tools/battery/inhouse.json` (aspirin, citric acid, HEPES, MOPS,
  L-ascorbate, L-cystine, L-glutamate, KDP, YAG, rock salt) with their reference cells and formulas. Only
  as generic benchmarks: a *named user dataset* that happens to be one of them is still off limits.
- **Exception - open battery arm:** public PDB depositions (plus a few openly published small-molecule
  sets); their PDB IDs and deposited space groups, cells and resolutions may appear in the manifest,
  reports and commits. The private arm's names, paths, cells and statistics never enter the repository.
- **Tests** otherwise use neutral names (`tetragonal_uc`) and synthetic cells, not real parameters.

A bug found on a specific dataset is committed as the *behaviour* ("de-novo indexing adopted a spurious
axis-multiple supercell"), never the dataset.

## Licences and academic credit

Two obligations, neither substitutes for the other: **vendoring or linking CODE** creates a **licence**
obligation (`licenses/` + `THIRD_PARTY_NOTICES.md`); **reimplementing an algorithm from a PAPER**
creates an obligation of **academic credit** (`docs/ACKNOWLEDGEMENT.md` + a comment at the algorithm).
Source *and* paper: do both.

**Transparency and disclosure are the top rule:** cite what we use or follow, always - a paper, a
program, a library. Naming and citing other software is expected, in the docs, in
`docs/ACKNOWLEDGEMENT.md` and at the algorithm in the source.

**Licences.** Vendored code keeps the upstream licence file beside it (`compression/lz4/LICENSE`,
`gemmi_gph/LICENSE.txt`, ...) and the adapted file's header names the upstream URL and licence
(`image_analysis/spot_finding/StrongPixelSet.cpp` is the model). Then add the path to
`licenses/COLLECT.sh`, run `bash licenses/COLLECT.sh` (writes the committed `licenses/<component>.txt`),
and add a row to the root `THIRD_PARTY_NOTICES.md` (component, path, copyright, SPDX id, link). Both
are required. `docs/THIRD_PARTY_NOTICES.md` is **generated** by `update_version.sh` - never hand-edit.
Install rules already ship `LICENSE`, the notices, `docs/ACKNOWLEDGEMENT.md` and `licenses/` in every
component's `share/doc/jfjoch_<component>` (inside the `.app` on macOS).
- The **XDS plugin** ships its own notices (`xds-plugin/THIRD_PARTY_NOTICES.md` +
  `JFJOCH_XDS_PLUGIN_LICENSES` in its CMakeLists); update both when its link line changes.
- A **build-time dependency** (`FetchContent`/`ExternalProject`) is handled the same way, but
  `COLLECT.sh` reads its licence from `_deps/` (needs a configured build) and the row goes in the
  "Fetched at build time" table. npm dependencies are covered by `npm run licenses` in `make frontend`.

**Acknowledgements.** An external *work* (paper, program, approach) gets a short paragraph in
**`docs/ACKNOWLEDGEMENT.md`** saying what was taken and from whom, with the citation; if the method is
described in `docs/CPU_DATA_ANALYSIS.md`, add the paper to its `## References` too.

**Citations.** Verify every DOI; if you cannot, omit it and say so - never invent a DOI.
- Paper: `P. R. Evans, "An introduction to data reduction: space-group determination, scaling and
  intensity statistics" (2011), Acta Cryst. D67, 282-292 [doi:10.1107/S090744491003982X](https://doi.org/10.1107/S090744491003982X).`
- Software: `[DIALS](https://dials.github.io/): G. Winter, D. G. Waterman, J. M. Parkhurst et al.,
  "DIALS: implementation and evaluation of a new integration package" (2018), Acta Cryst. D74, 85-97
  [doi:10.1107/S2059798317017235](https://doi.org/10.1107/S2059798317017235).`

**In-source credit** goes **at the algorithm** (function, loop, setting), not in the file header (SPDX
only). One line, no DOI or URL, e.g. `// Following Kabsch (2010) Acta Cryst. D66, 133-144`. Don't
duplicate a credit an adjacent comment already carries.

### Other programs

The policy, for people and agents:

- **Never read CCP4 or Phenix source code** (hard rule): do not open, read, grep, `sed`, `curl` or clone CCP4 or
  Phenix source, or anything in their install trees - the applications (aimless, pointless, ctruncate,
  refmac, phaser, phenix.refine, xtriage, ...), their Python layers, and every library copy that came
  with an installation. Their licences do not allow taking their code, and a reimplementation written
  after reading it (translation, paraphrase, lifted constants or selection rules) is derived from it.
- **No functional copying of proprietary or closed software by reverse engineering**, even where it
  would be legally allowed.
- **Allowed:** using other programs as references and as black boxes (running them, comparing with
  them, their logs, output, `--help` and `--show-defaults`); ensuring compatibility (file formats,
  conventions); understanding what they do from published papers, official manuals and documentation,
  and mailing lists (CCP4BB, phenixbb). What could only be learned from source we may not read is not
  available: derive it, measure it from output, or ask the owner.
- **Data-quality indicators** may be made consistent with other programs' output, without reading their
  source. Redoing the method from its paper is strongly preferred. Where matching would need significant
  reverse engineering of hardcoded thresholds or detailed rules, we do our own thing and document the
  difference from the existing software: inventing our own indicators would be counterproductive,
  documenting the difference is not.
- **Briefs** for design work on a method that a closed program, or one whose source we may not read,
  also implements (scaling, intensity statistics, twinning, French-Wilson, refinement, MR, bulk
  solvent, ...) describe the behaviour wanted and carry this policy.

**Open-source code under permissive licences may be read and is preferred for reuse** over writing the
same thing again - only from its own upstream repository, never from a copy bundled with another
program's installation:

| Project | Licence | Read it from |
|---|---|---|
| cctbx_project (cctbx, mmtbx, iotbx, scitbx, ...) | BSD-3-Clause-LBNL | [github.com/cctbx/cctbx_project](https://github.com/cctbx/cctbx_project) |
| DIALS (incl. dxtbx) | BSD-3-Clause | [github.com/dials](https://github.com/dials) |
| gemmi | MPL-2.0 | [github.com/project-gemmi/gemmi](https://github.com/project-gemmi/gemmi), or `gemmi_gph/` |

The CCP4 Monomer Library (LGPL-3) is likewise open and used from its own repository.

**Their licence conditions travel with whatever we take, always.**
- **Code** adapted from them (even one function or a rule rewritten in our words) is handled as vendored
  code: licence text via `licenses/COLLECT.sh`, a `THIRD_PARTY_NOTICES.md` row, upstream URL, copyright
  and licence in the file header, SPDX naming both licences (e.g. `GPL-3.0-only AND MPL-2.0`). MPL-2.0
  is file-level copyleft: a file carrying gemmi code stays available under MPL-2.0.
- **A method or constant** gets an `ACKNOWLEDGEMENT.md` entry and an in-source credit naming the project.
- Attribution goes **in the same commit** as the code, never "later".

**Attribute, and attribute accurately.** Say "as X does" where X's docs, output or (for the
open-source projects) repository show it; do not guess what a program does inside. Name the component
that does it: cctbx (`iotbx.merging_statistics`), not "Phenix", where the code is cctbx; gemmi where we
call gemmi.

## Local end-to-end run (no detector / no FPGA)

Without a `pcie` entry in its config the broker runs on `MockAcquisitionDevice` (`acquisition_device/`),
a black-box mock of the FPGA card's host interface (frames, completions, counters, start/stop/cancel,
frame generator, error/timeout paths) that computes nothing: images are the uploaded generator images,
spot-finding/ROI/azimuthal results are zero. It also carries the receiver, state-machine and writer
tests. Walkthrough: `docs/JFJOCH_BROKER.md`.

```
cd build/broker && ./jfjoch_broker ../../etc/broker_local.json 5232   # config JSON + HTTP port
cd tests/test_data && python jfjoch_broker_test.py                     # separately: feed image, start
# observe at http://localhost:5232 ; HDF5 is written under build/broker
```

Example configs: `etc/broker_local.json`, `broker_eiger.json`, `broker_crmx.json` (schema
`jfjoch_settings` in `broker/jfjoch_api.yaml`).

## Architecture

**Online data flow:** detector -> FPGA acquisition (`fpga/`, `acquisition_device/`) -> `receiver/`
builds full images -> `image_pusher/` streams CBOR images over ZeroMQ or TCP -> `image_puller/` feeds
`jfjoch_writer` (`writer/`), which writes NXmx HDF5. The broker also emits low-rate preview and metadata
streams (`preview/`).

**Writer files:** dataset-wide metadata (geometry, detector config, ROI/azimuthal definitions) goes to
the **master** file in `writer/HDF5NXmx.cpp` (`NXmx` class); per-image arrays go to the **data** files
via the `HDF5DataFilePlugin` subclasses. Put shared metadata in `NXmx`, not in a plugin. The
`FileWriterFormat`s (`common/JFJochMessages.h`) are `NXmxLegacy` (master + `_data_NNNNNN.h5` via
external links), `NXmxVDS` (virtual datasets, the default) and `NXmxIntegrated` (one file, where master
and data are the same); per-image plugins must work for all three. (`DataOnly`, `NoFile` are non-NXmx;
values 4/5 are retired CBF/TIFF kept only in the OpenAPI enum.)

**Two acquisition workflows:** FPGA (JUNGFRAU at PSI: masking, summation, spot finding, ROI/azimuthal
integration, compression on the FPGA) and DECTRIS SIMPLON (EIGER, no FPGA: the same analysis on CPU via
`image_analysis/`). ROI and azimuthal features exist in **both**.

**`jfjoch_broker`** (`broker/`): HTTP/REST + OpenAPI control plane, FPGA configuration, image building,
ZeroMQ output. `JFJochStateMachine` drives state, `JFJochServices` wires the pieces,
`OpenAPIConvert`/`JFJochBrokerParser` translate between the API model and internal types.

**Three frontends share `image_analysis/`** (`JFJochImageAnalysis`): `jfjoch_broker` (online, FPGA +
GPU), `jfjoch_viewer` (Qt desktop, `viewer/`, results not persisted) and `rugnux`.

**`rugnux`** (`rugnux/rugnux_cli.cpp` on the `JFJochRugnux` library; the data-processing half, see
`docs/NAMING.md`): offline batch over stored images (NXmx/EIGER/Jungfraujoch masters, CBF/marCCD/SMV
sweeps, Cheetah HDF5/CXI, LCLS XTC); live collections are processed by the broker's Rugnux Live.
Invoked as `rugnux [options] <input> [<input> ...]`; model, reference or restraint files among the inputs
are recognised by content. **No `--help`**: no arguments prints a short usage; `docs/RUGNUX_CLI.md`
lists every option and must stay in step with the parser. Rotation vs stills is auto-detected from the
goniometer axis. Merging is on by default and writes `.mtz`/`.cif`/`.hkl` (plus `_process.h5` only with
`--write-process-h5`); `--no-merge` writes only `_process.h5`. `--mode`: `mx` (full pipeline, default),
`azint`, `scale` (re-scale/merge a `_process.h5`), `calibration` (geometry from calibrant rings to a
`.poni`; `--calibrant`, `--calibration rings|spots`), `refine` (refine `--model` against merged
structure factors from MTZ/SF-mmCIF; no images).

**`image_analysis/`**: `spot_finding`, `indexing`, `lattice_search`, `geom_refinement`,
`bragg_prediction`, `bragg_integration`, `image_preprocessing`, `azint`, `roi`, `scale_merge`,
`structure_refinement` (model refinement, MR), plus `rotation_indexer/`, `dark_mask_analysis/`,
`hot_pixels/` and `beam_stop/` (`ShadowFinder` runs by default in rugnux) compiled into
`JFJochImageAnalysis`. Least squares use **Ceres** (fetched in `image_analysis/CMakeLists.txt` with
abseil; no MKL, no Ceres-CUDA, CXX_THREADS). Indexer: `-X Auto|FFT|cuFFT|FFTW|FFBIDX|None` (`Auto` =
GPU when present, else `fftw`). `ffbidx` wants a known cell (`-C`) and suits sparse serial stills; `fft`
indexes de novo for strong rotation data and is the algorithm (`common/CudaFFT` on GPU, pocketfft without or under
`--no-gpu`); `cufft`/`fftw` name one implementation each. Only the CLI spells it so: internally and in the
OpenAPI, `FFT` is the GPU implementation (the CLI's `cufft`).

**FPGA** (`fpga/`): `hls/` (Vitis HLS kernels) and `hls_tb/` are reference only - nothing builds them,
no Xilinx headers in the tree; `fpga/CMakeLists.txt` adds only `pcie_driver/` (kernel module) and
`host_library/` (host driver). `hdl/` is the Verilog RTL; `hls_simulation/` holds only the packet-layout
headers shared with the HLS. Algorithms: `docs/FPGA_DATA_ANALYSIS.md`. Software is tested on
`MockAcquisitionDevice`, not a firmware simulation.

**Other:** `detector_control/` (SLS/JUNGFRAU and DECTRIS SIMPLON wrappers; `SLSDetectorWrapper` is
compiled once per slsDetectorPackage version into `libjfjoch_sls8.so`/`libjfjoch_sls9.so`, which
`SLSDetectorLoader` opens by the `sls_detector_version` of the detector setup), `jungfrau/` (ADU->energy
gain/pedestal calibration), `common/` (geometry, experiment, image buffer, CUDA wrappers; linked nearly
everywhere), `compression/` (vendored bitshuffle, bitshuffle_hperf, LZ4; zstd fetched; `BSHUF_LZ4`,
`BSHUF_ZSTD`, `BSHUF_ZSTD_RLE`, `BSHUF_ZSTD_RLE_HUFF`), `frame_serialize/` (CBOR codec), `reader/`
(HDF5 read-back), `gemmi_gph/` (vendored GEMMI, MTZ/XDS_ASCII I/O), `xds-plugin/` (XDS HDF5 plugin).

## Portability (jfjoch_viewer)

Cross-platform support is a goal **only for `jfjoch_viewer` and its dependency tree**: keep it and every
library it links (`common/`, `image_analysis/`, `reader/`, `gemmi_gph/`, ...) **MSVC-compatible**. The
rest (broker, receiver, FPGA host, detector control) is Linux-only; don't constrain it for portability.

- **Windows/MSVC** is the primary target, and the goal is MSVC *and* CUDA (`JFJOCH_USE_CUDA=ON`): the
  full GPU path (`ffbidx`, GPU `fft`) is wanted, not a CPU fallback. Avoid GCC/Clang-only extensions,
  POSIX-only APIs and other non-MSVC constructs in viewer-reachable code, CUDA-reachable code included.
- **macOS** is a nice-to-have with no CUDA, so everything the viewer uses needs a working non-CUDA path
  (`JFJOCH_USE_CUDA=OFF`, `fftw` indexer) - the macOS fallback, not the Windows configuration. macOS has
  **Metal** engines (`IF (APPLE)` sources, `.metal` kernels compiled at first use).
- **The CPU engine is the reference for every GPU engine, CUDA and Metal**: a GPU engine matches it bit
  for bit, or to a stated, tested tolerance listed in the `gpu-engine-parity` skill.

On Windows only Qt must be installed first; zlib, Eigen, libtiff and Mbed TLS come from the build
(see Build for the `OVERRIDE_FIND_PACKAGE` ban).

## OpenAPI is the single source of truth

`broker/jfjoch_api.yaml` defines the entire REST API **and the shared data schemas**. Generated code is
**never hand-edited**:
- C++ server model -> `broker/gen/` (cpp-pistache-server; compiled as `JFJochAPI`).
- Python client -> `python-client/` (openapi-generator 7.20.0, `-g python`; PyPI `jfjoch-client`,
  import `jfjoch_client`; gitignored).
- TypeScript client -> `frontend/src/client/` (hey-api `openapi-ts`, `npm run openapi`).
- Async Python client `jfjoch-client-async` (import `jfjoch_client_async`; generator 7.28.0, `httpx2`):
  `gen_python_client.sh [sync|async]` builds either or both into gitignored `python-client[-async]/`
  and `dist/`. `update_version.sh` doesn't touch it; in CI it is `continue-on-error` and its pypi.org
  upload best-effort. Usage: `docs/PYTHON_CLIENT.md`.

When you change the YAML, regenerate the relevant clients. For a version bump write `VERSION` and run
`update_version.sh`: it rewrites the version in the YAML, `CITATION.cff`, `frontend/src/version.ts`,
`frontend/package.json`, `docs/conf.py`, the python client, the Redoc html, the FPGA HDL and PCIe
driver, and itself `git rm`s/`git add`s the generated trees (`broker/gen/model`, `frontend/src/client`,
`docs/python_client`). It needs network access (downloads `openapi-generator-cli.jar`, runs `npm install`).

## Frontend

React 19 + TypeScript 6 + MUI 6 + Vite 8 (`frontend/`), Plotly charts (`react-plotly.js`). Data layer
generated from the OpenAPI (`@hey-api/openapi-ts`: fetch client + TanStack Query hooks + zod; config
`frontend/openapi-ts.config.ts`). Scripts: `npm start`, `npm run build` (tsc + vite), `npm run openapi`,
`npm run redocly4broker` (`broker/redoc-static.html`), `npm run licenses`, `npm run docs`.

## Adding a per-image scalar quantity

A per-image scalar (like `bkg_estimate`) crosses every layer from analysis to frontend; follow the
`add-per-image-scalar` skill, which lists each file to touch.
