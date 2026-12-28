// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <algorithm>
#include <numeric>
#include <array>
#include <atomic>
#include <chrono>
#include <cerrno>
#include <cmath>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <csignal>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include "../broker/ModulePlacementConvert.h"
#include <functional>
#include <future>
#include <mutex>
#include <optional>
#include <set>
#include <getopt.h>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <thread>
#include <type_traits>
#include <vector>
#ifndef _WIN32
#include <fcntl.h>
#include <unistd.h>
#endif

#include "../reader/JFJochHDF5Reader.h"
#include "../reader/JFJochMultiReader.h"
#include "../reader/JFJochCBFReader.h"
#include "../reader/JFJochMarCCDReader.h"
#include "../reader/JFJochSMVReader.h"
#include "../reader/JFJochXFELReader.h"
#include "../reader/JFJochXTCReader.h"
#include "../reader/CrystFELGeometry.h"
#include "../reader/NXmxModules.h"
#include "../reader/JFJochSFRMReader.h"
#include "../writer/NXmxModules.h"
#include <hdf5.h>
#include <spdlog/details/log_msg.h>
#include <spdlog/sinks/base_sink.h>
#include <spdlog/details/file_helper.h>
#include <spdlog/sinks/dist_sink.h>
#include <spdlog/sinks/ringbuffer_sink.h>
#include <spdlog/sinks/stdout_color_sinks.h>

#include "../common/Logger.h"
#include "../common/ThreadAffinity.h"
#include "../common/GitInfo.h"
#include "../common/time_utc.h"
#include "../common/Definitions.h"
#include "../common/DiffractionExperiment.h"
#include "../common/PixelMask.h"
#include "../preview/JFJochTIFF.h"
#include "../common/CUDAWrapper.h"
#include "../common/JFJochMath.h"
#include "../image_analysis/bragg_integration/CalcISigma.h"
#include "../image_analysis/geom_refinement/Calibrants.h"
#include "../image_analysis/indexing/IndexerThreadPool.h"
#include "../image_analysis/LoadFCalcFromMtz.h"
#include "../image_analysis/SensorAbsorption.h"
#include "../image_analysis/UpdateReflectionResolution.h"
#include "../image_analysis/WriteReflections.h"
#include "../image_analysis/scale_merge/CrystalSetting.h"   // CellInBasis, HklOperator
#include "../image_analysis/lattice_search/LatticeSearch.h"
#include "../image_analysis/scale_merge/Merge.h"
#include "../image_analysis/scale_merge/RfreeFlags.h"
#include "../image_analysis/scale_merge/ReindexAmbiguity.h"   // MatchReference
#include "../image_analysis/scale_merge/ReferenceFreeReindex.h"
#include "../image_analysis/scale_merge/ScaleOnTheFly.h"
#include "../image_analysis/scale_merge/StillsObservationStore.h"
#include "../image_analysis/scale_merge/StillsPartialityRefine.h"
#include "../image_analysis/scale_merge/SublatticeRelabel.h"
#include "../common/HostMemory.h"
#include "../common/ParallelFor.h"
#include "../image_analysis/scale_merge/RotationScaleMerge.h"
#include "../image_analysis/scale_merge/ResolutionCutoff.h"
#include "../image_analysis/scale_merge/AnisotropyAnalysis.h"
#include "../image_analysis/scale_merge/FrenchWilson.h"
#include "../image_analysis/scale_merge/TwinningAnalysis.h"
#include "../image_analysis/scale_merge/TranslationalNCS.h"
#include "../image_analysis/scale_merge/SearchSpaceGroup.h"
#include "Rugnux.h"
#include "StillsLiveMerge.h"
#include "RugnuxDefaults.h"
#include "../image_analysis/structure_refinement/ModelValidation.h"
#include "../image_analysis/structure_refinement/MonomerLibrary.h"
#include "../writer/RugnuxReflectionFile.h"
#include "RugnuxRefine.h"
#include "../writer/WriteModel.h"
#include "../writer/RugnuxModelFile.h"
#include "ResultReport.h"
#include "ModelStep.h"
#include "ModelStage.h"
#include "MergeAnalyses.h"
#include "RugnuxOutputFiles.h"
#include "RugnuxConsole.h"
#include "RugnuxInputKind.h"
#include "RugnuxSweeps.h"
#include "RugnuxSplit.h"
#include "RugnuxJointSweeps.h"
#include "../image_analysis/scale_merge/RockingWidthChoice.h"
#ifdef __APPLE__
#include "../image_analysis/bragg_integration/BraggIntegrationEngineMetal.h"
#endif


// Default rot3d per-frame scale-G smoothing range (XDS DELPHI-like), in degrees of rotation.
constexpr double SMOOTH_G_DEFAULT_DEG = 5.0;

// Default rot3d per-batch relative-B batch width (bare --relative-b), in degrees of rotation.
constexpr double RELATIVE_B_DEFAULT_DEG = 10.0;

// What the run does (--mode). Each of these was once a flag of its own; one option keeps them
// mutually exclusive by construction.
enum class RugnuxMode { MX, Azint, Scale, Calibration, Refine };

// --sweeps: several rotation sweeps as one dataset (joint), or each alone into <prefix>_s<k> (separate).
// All: joint, with every sweep placed on the reference's axes joined whatever its intensities say (KeepEverySweep).
enum class RugnuxSweepsMode { Joint, All, Separate };

// Azimuthal sectors used by --mode calibration --calibration rings when --azim-phi-bins was not given.
// The default of 1 is a plain radial profile, in which a ring has been averaged over every direction so
// nothing is left to say where its centre is (RingsFromAzimuthalProfile refuses below 4). Sweeping the
// count on a LaB6 exposure and on a crystal's ice rings, 32 and above agree to about 0.1 px and the
// residual is flat, while 8 sectors is visibly coarser (0.3 px away, twice the residual). Going higher
// buys nothing and runs into the 65534-bin limit on q x azimuth, so 32 is the default.
constexpr int CALIBRATION_AZIM_BINS_DEFAULT = 32;

// A module placement file (docs/RUGNUX_FORMATS.md, Module placement file): the dataset_settings fragment
// {"module_placement": [...]} of the broker's /start, read and written through the OpenAPI model.
std::vector<ModulePlacement> ReadModulePlacementFile(const std::string &path) {
    std::ifstream in(path);
    if (!in)
        throw std::runtime_error("cannot open the file");
    std::stringstream text;
    text << in.rdbuf();
    return ParseModulePlacement(text.str());
}

void WriteModulePlacementFile(const std::string &path, const DetectorModules &modules) {
    std::ofstream out(path);
    out << ModulePlacementJson(modules);
    if (!out)
        throw std::runtime_error("write failed");
}

// The usage is the quick start: one section per mode, then the options most runs need. Every
// option, with what it does, is in docs/RUGNUX_CLI.md - keep the two consistent.
void print_usage() {
    std::cout << R"(Usage: rugnux [options] <input> [<input> ...]

Most datasets need no option beyond -o. Inputs are files, never a directory; a model or reflection
file among them is recognised by its contents.

Rotation data (--mode mx, the default; chosen when the file's goniometer axis turns)
  rugnux -o myrun dataset_master.h5              NXmx / EIGER / Jungfraujoch master file
  rugnux -o myrun sweep_00001.cbf                CBF, marCCD or SMV sweep: name one frame
  rugnux -o myrun a_master.h5 b_master.h5      several sweeps of one crystal, merged as one
  rugnux -o myrun dataset_master.h5 model.cif    with a model (or --model model.cif)
  A model is placed and refined after merging; it does not change the processing.

Serial stills (--mode mx; chosen when there is no goniometer axis or it does not turn)
  rugnux -o serial *_master.h5                   several NXmx masters of one setup, as one run
  rugnux -o serial -C 79,79,38,90,90,90 -S P43212 run*.h5    SACLA (Cheetah HDF5)
  rugnux -o serial -C 79,79,38,90,90,90 -S P43212 *.cxi      Cheetah CXI
  rugnux -o serial -C 79,79,38,90,90,90 -S P43212 *.xtc      LCLS-I XTC streams
  rugnux -o tr experiment.json                   dark/light or time points: a split description
                                                 (docs: RUGNUX_SPLIT), each group merged on its own
  Giving the known cell (-C) and space group (-S) is recommended for stills. Several inputs are
  one dataset, read in the order given. --model works as for rotation data; --force-still
  processes rotation sweeps as stills, several of them as one run.

Refinement (--mode refine)
  rugnux --mode refine -o refined data.mtz model.cif
  rugnux -o refined data.mtz model.cif ligand.cif   the same: no images given; with a restraint file
  Refines the model against merged data (MTZ or structure-factor mmCIF); no images are read.

Detector calibration (--mode calibration)
  rugnux --mode calibration --calibrant lab6 -o det LaB6_master.h5
  Geometry from a powder standard's rings (lab6|agbh|ceo2|si|ice): writes det.poni, det.json.

Azimuthal integration (--mode azint)
  rugnux --mode azint -o profiles dataset_master.h5
  Azimuthal integration only, no spot finding or indexing: writes profiles_process.h5.

Re-merging (--mode scale)
  rugnux --mode scale -o remerged -A myrun_process.h5
  rugnux --mode scale -o combined run1_process.h5 run2_process.h5   stills of several runs, as one
  Re-scales and merges the reflections of a _process.h5 written with --write-process-h5; after the
  merge, as --mode mx (with --model or --mr: placed, refined, its files and report).

Basic options
  -o, --output-prefix <txt>      Prefix of every output file (default: output)
  -C, --unit-cell <cell>         Known unit cell a,b,c,alpha,beta,gamma (A, deg); helps stills.
                                 Without -S its angles, read as typed (90 means exactly 90), fix
                                 the crystal system, kept on the axes as typed
  -S, --space-group <sg>         Known space group, number or symbol: 96 or P43212
  -A, --anomalous                Merge Friedel pairs apart (anomalous statistics)
  --scaling-high-resolution <A>  High-resolution limit (default: from the CC1/2 fall-off)
  --model <file>                 Atomic model (PDB/mmCIF) to place, refine and validate with
  --no-refine                    Place and score the model, but do not refine it
  --refine-solvent               Also build waters and relabel ions in the refined model (default off)
  --restraints <file>            Restraint dictionary (.cif) for a ligand the built-in one lacks; repeatable
  -z, --reference <file>         Reference reflections of the same crystal form (MTZ/mmCIF)
  -s, --start-image <num>        First image (default: 0); several sweeps: one value, or one per sweep (0,100,0)
  -e, --end-image <num>          End image, exclusive (default: all); a list as for -s
  --beam-x <px>, --beam-y <px>   Beam centre, overriding the file
  --detector-distance <mm>       Detector distance, overriding the file
  --wavelength <A>               Wavelength, overriding the file
  --oscillation <deg>            Rotation per image, overriding the file
  --rotation-axis <x,y,z>        Rotation axis as an NXmx file states it, overriding the file; with
                                 --oscillation a file without a goniometer is a rotation sweep
  -N, --threads <num>            Limit the threads (default: every CPU the run may use)
  --no-gpu                       CPU only, even where a GPU is present
  --no-merge                     No scaling or merging; write the per-image _process.h5
  --write-process-h5             Also write the (large) _process.h5 when merging
  --sweeps separate              Several rotation sweeps (masters or frame templates): each alone,
                                 into <prefix>_s<k>_*, instead of merged as one dataset
  --sweeps all                   Merged as one dataset with every sweep joined, also one judged not isomorphous
  -v, --verbose                  Whole log on the terminal (it is always in <prefix>_log.txt)

All options (about 120, for unusual data and diagnosis), each with what it does:
  share/doc/jfjoch_rugnux/html/RUGNUX_CLI.html   in the release archive, beside bin/
  https://jungfraujoch.readthedocs.io/en/latest/RUGNUX_CLI.html
)";
}

enum {
    OPT_SPOT_SIGMA = 1000,
    OPT_SPOT_THRESHOLD,
    OPT_MIN_PIX_PER_SPOT,
    OPT_ADAPTIVE_SPOTS,
    OPT_NO_ADAPTIVE_SPOTS,
    OPT_SPOT_FALSE_PIXELS,
    OPT_SPOT_RESOLUTION,
    OPT_SPOT_LOW_RESOLUTION,
    OPT_MAX_SPOTS,
    OPT_MIN_PARTIALITY,
    OPT_MIN_IMAGE_CC,
    OPT_HOST_MEMORY,
    OPT_SEARCH_MIN_ZETA,
    OPT_SCALING_ITERATIONS,
    OPT_SCALING_HIGH_RESOLUTION,
    OPT_SCALING_LOW_RESOLUTION,
    OPT_RESOLUTION_CUTOFF,
    OPT_RESOLUTION_CC_TARGET,
    OPT_RESOLUTION_SHELLS,
    OPT_REPORT_RESOLUTION,
    OPT_FORCE_ROTATION_LATTICE,
    OPT_MIN_INDEXED_SPOTS,
    OPT_ROTATION_NO_POSTREFINE,
    OPT_PREPASS_FRACTION,
    OPT_ROTATION_SCALE,
    OPT_OSCILLATION,
    OPT_ROTATION_AXIS,
    OPT_BACKGROUND_CLIP,
    OPT_BACKGROUND_RADIAL,
    OPT_REFINE_GEOMETRY,
    OPT_DETECT_BEAM_STOP,
    OPT_BEAM_CENTER_CHECK,
    OPT_BANDWIDTH,
    OPT_INTEGRATION_RADIUS,
    OPT_ADAPTIVE_INTEGRATION_RADIUS,
    OPT_INTEGRATION_STENCIL,
    OPT_BACKGROUND_TRIM,
    OPT_OVERLAP,
    OPT_OVERLAP_MINPK,
    OPT_MAX_HKL,
    OPT_INTEGRATION_HIGH_RES,
    OPT_REJECT_OUTLIERS,
    OPT_REFERENCE_COLUMN,
    OPT_FREE_FLAGS,
    OPT_MODEL,
    OPT_CRYSTFEL_GEOMETRY,
    OPT_MR,
    OPT_NO_REFINE,
    OPT_REFINE_SOLVENT,
    OPT_NO_REFINE_SOLVENT,
    OPT_RESTRAINTS,
    OPT_EXPORT_UNMERGED,
    OPT_NO_EXPORT_UNMERGED,
    OPT_EXPORT_UNMERGED_PARTIALS,
    OPT_EXPORT_OBSERVATIONS,
    OPT_STILLS_WINDOW_SIGMAS,
    OPT_DUMP_OBSERVATIONS,
    OPT_INTEGRATOR,
    OPT_SIMPLE_STILLS,
    OPT_LIVE_CHECKPOINTS,
    OPT_LIVE_FINAL_FULL,
    OPT_SCALE_FULLS,
    OPT_CAPTURE_UNCERTAINTY,
    OPT_MIN_CAPTURED_FRACTION,
    OPT_MOSAICITY,
    OPT_PREDICTION_MOSAICITY,
    OPT_SMOOTH_G,
    OPT_RELATIVE_B,
    OPT_NO_SCALING_CORRECTIONS,
    OPT_NO_EXPECTED_VARIANCE_MERGE,
    OPT_DETECT_ICE_RINGS,
    OPT_INDEX_ICE_RINGS,
    OPT_ICE_MIN_SCORE,
    OPT_ICE_MIN_SPOT_RATIO,
    OPT_NO_SCALE_FULLS,
    OPT_WRITE_PROCESS_H5,
    OPT_FINALIST_LEDGER,
    OPT_SIMULATE_LIVE,
    OPT_FAST_LIVE,
    OPT_DEVELOPER,
    OPT_NO_GPU,
    OPT_FORCE_STILL,
    OPT_AZIM_MIN_Q,
    OPT_AZIM_MAX_Q,
    OPT_AZIM_PHI_BINS,
    OPT_AZIM_Q_BINS,
    OPT_AZIM_Q_BINNING,
    OPT_MODE,
    OPT_CALIBRANT,
    OPT_CALIBRATION,
    OPT_NO_MERGE,
    OPT_CELL_FROM_FILE,
    OPT_POLARIZATION_CORRECTION,
    OPT_SOLID_ANGLE_CORRECTION,
    OPT_FLIGHT_PATH,
    OPT_BEAM_X,
    OPT_BEAM_Y,
    OPT_DETECTOR_DISTANCE,
    OPT_WAVELENGTH,
    OPT_PIXEL_SIZE,
    OPT_GAIN,
    OPT_SATURATION,
    OPT_MASK_GOOD,
    OPT_MASK_BAD,
    OPT_MASK,
    OPT_MASK_ADD,
    OPT_REFINE_MODULES,
    OPT_MODULE_GEOMETRY,
    OPT_MODULE_PLACEMENT,
    OPT_ROT1,
    OPT_ROT2,
    OPT_ROT3,
    OPT_DETECTOR_MIRROR_Y,
    OPT_DETECTOR_QUARTER_TURNS,
    OPT_FFT_MIN_UNIT_CELL,
    OPT_POLARIZATION,
    OPT_NO_REFINE_TILT,
    OPT_REFINE_SCORE_ONLY,
    OPT_REFINE_D_MIN,
    OPT_SWEEPS,
    OPT_STILLS_WIDTH_FROM
};

static option long_options[] = {
    {"verbose", no_argument, nullptr, 'v'},
    {"output-prefix", required_argument, nullptr, 'o'},
    {"threads", required_argument, nullptr, 'N'},
    {"start-image", required_argument, nullptr, 's'},
    {"end-image", required_argument, nullptr, 'e'},
    {"stride", required_argument, nullptr, 't'},
    {"indexing-algorithm", required_argument, nullptr, 'X'},
    {"unit-cell", required_argument, nullptr, 'C'},
    {"min-indexed-spots", required_argument, nullptr, OPT_MIN_INDEXED_SPOTS},
    {"reference", required_argument, nullptr, 'z'},
    {"reference-mtz", required_argument, nullptr, 'z'},
    {"reference-column", required_argument, nullptr, OPT_REFERENCE_COLUMN},
    {"free-flags", required_argument, nullptr, OPT_FREE_FLAGS},
    {"model", required_argument, nullptr, OPT_MODEL},
    {"crystfel-geometry", required_argument, nullptr, OPT_CRYSTFEL_GEOMETRY},
    {"mr", required_argument, nullptr, OPT_MR},
    {"no-refine", no_argument, nullptr, OPT_NO_REFINE},
    {"refine-solvent", no_argument, nullptr, OPT_REFINE_SOLVENT},
    {"no-refine-solvent", no_argument, nullptr, OPT_NO_REFINE_SOLVENT},
    {"restraints", required_argument, nullptr, OPT_RESTRAINTS},
    {"refine-score-only", no_argument, nullptr, OPT_REFINE_SCORE_ONLY},
    {"refine-d-min", required_argument, nullptr, OPT_REFINE_D_MIN},
    {"sweeps", required_argument, nullptr, OPT_SWEEPS},
    {"export-unmerged", no_argument, nullptr, OPT_EXPORT_UNMERGED},
    {"no-export-unmerged", no_argument, nullptr, OPT_NO_EXPORT_UNMERGED},
    {"export-unmerged-partials", no_argument, nullptr, OPT_EXPORT_UNMERGED_PARTIALS},
    {"export-observations", no_argument, nullptr, OPT_EXPORT_OBSERVATIONS},
    {"stills-window-sigmas", required_argument, nullptr, OPT_STILLS_WINDOW_SIGMAS},
    {"stills-width-from", required_argument, nullptr, OPT_STILLS_WIDTH_FROM},
    {"dump-observations", required_argument, nullptr, OPT_DUMP_OBSERVATIONS},
    {"space-group", required_argument, nullptr, 'S'},
    {"anomalous", no_argument, nullptr, 'A'},
    {"mode", required_argument, nullptr, OPT_MODE},
    {"calibrant", required_argument, nullptr, OPT_CALIBRANT},
    {"calibration", required_argument, nullptr, OPT_CALIBRATION},
    {"no-refine-tilt", no_argument, nullptr, OPT_NO_REFINE_TILT},
    {"no-merge", no_argument, nullptr, OPT_NO_MERGE},
    {"cell-from-file", no_argument, nullptr, OPT_CELL_FROM_FILE},
    {"scale-fulls", no_argument, nullptr, OPT_SCALE_FULLS},
    {"no-scale-fulls", no_argument, nullptr, OPT_NO_SCALE_FULLS},
    {"write-process-h5", no_argument, nullptr, OPT_WRITE_PROCESS_H5},
    {"finalist-ledger", no_argument, nullptr, OPT_FINALIST_LEDGER},
    {"simulate-live", required_argument, nullptr, OPT_SIMULATE_LIVE},
    {"fast-live", no_argument, nullptr, OPT_FAST_LIVE},   // the broker's live run (ProcessConfig::fast_live)
    {"developer", no_argument, nullptr, OPT_DEVELOPER},
    {"no-gpu", no_argument, nullptr, OPT_NO_GPU},
    {"smooth-g", optional_argument, nullptr, OPT_SMOOTH_G},
    {"relative-b", optional_argument, nullptr, OPT_RELATIVE_B},
    {"no-scaling-corrections", no_argument, nullptr, OPT_NO_SCALING_CORRECTIONS},
    {"no-expected-variance-merge", no_argument, nullptr, OPT_NO_EXPECTED_VARIANCE_MERGE},
    {"geom-refine", required_argument, nullptr, 'r'},

    {"two-pass-rotation", optional_argument, nullptr, 'R'},
    {"force-still", no_argument, nullptr, OPT_FORCE_STILL},
    {"azim-q-spacing", required_argument, nullptr, 'q'},
    {"azim-min-q", required_argument, nullptr, OPT_AZIM_MIN_Q},
    {"azim-max-q", required_argument, nullptr, OPT_AZIM_MAX_Q},
    {"azim-phi-bins", required_argument, nullptr, OPT_AZIM_PHI_BINS},
    {"azim-q-bins", required_argument, nullptr, OPT_AZIM_Q_BINS},
    {"azim-q-binning", required_argument, nullptr, OPT_AZIM_Q_BINNING},
    {"polarization-correction", required_argument, nullptr, OPT_POLARIZATION_CORRECTION},
    {"solid-angle-correction", required_argument, nullptr, OPT_SOLID_ANGLE_CORRECTION},
    {"flight-path", required_argument, nullptr, OPT_FLIGHT_PATH},
    {"beam-x", required_argument, nullptr, OPT_BEAM_X},
    {"beam-y", required_argument, nullptr, OPT_BEAM_Y},
    {"detector-distance", required_argument, nullptr, OPT_DETECTOR_DISTANCE},
    {"wavelength", required_argument, nullptr, OPT_WAVELENGTH},
    {"pixel-size", required_argument, nullptr, OPT_PIXEL_SIZE},
    {"gain", required_argument, nullptr, OPT_GAIN},
    {"saturation", required_argument, nullptr, OPT_SATURATION},
    {"mask-good", required_argument, nullptr, OPT_MASK_GOOD},
    {"mask-bad", required_argument, nullptr, OPT_MASK_BAD},
    {"mask", required_argument, nullptr, OPT_MASK},
    {"mask-add", required_argument, nullptr, OPT_MASK_ADD},
    {"rot1", required_argument, nullptr, OPT_ROT1},
    {"rot2", required_argument, nullptr, OPT_ROT2},
    {"rot3", required_argument, nullptr, OPT_ROT3},
    {"detector-mirror-y", no_argument, nullptr, OPT_DETECTOR_MIRROR_Y},
    {"detector-quarter-turns", required_argument, nullptr, OPT_DETECTOR_QUARTER_TURNS},
    {"fft-min-unit-cell", required_argument, nullptr, OPT_FFT_MIN_UNIT_CELL},
    {"polarization", required_argument, nullptr, OPT_POLARIZATION},
    {"force-rotation-lattice", required_argument, nullptr, OPT_FORCE_ROTATION_LATTICE},
    {"rotation-no-postrefine", no_argument, nullptr, OPT_ROTATION_NO_POSTREFINE},
    {"prepass-fraction", required_argument, nullptr, OPT_PREPASS_FRACTION},
    {"rotation-scale", required_argument, nullptr, OPT_ROTATION_SCALE},
    {"oscillation", required_argument, nullptr, OPT_OSCILLATION},
    {"rotation-axis", required_argument, nullptr, OPT_ROTATION_AXIS},
    {"refine-geometry", optional_argument, nullptr, OPT_REFINE_GEOMETRY},
    {"panel-refine", optional_argument, nullptr, OPT_REFINE_MODULES},
    {"module-geometry", required_argument, nullptr, OPT_MODULE_GEOMETRY},
    {"module-placement", required_argument, nullptr, OPT_MODULE_PLACEMENT},
    {"detect-beam-stop", optional_argument, nullptr, OPT_DETECT_BEAM_STOP},
    {"beam-center-check", optional_argument, nullptr, OPT_BEAM_CENTER_CHECK},


    {"spot-sigma", required_argument, nullptr, OPT_SPOT_SIGMA},
    {"spot-threshold", required_argument, nullptr, OPT_SPOT_THRESHOLD},
    {"min-pix-per-spot", required_argument, nullptr, OPT_MIN_PIX_PER_SPOT},
    {"adaptive-spots", no_argument, nullptr, OPT_ADAPTIVE_SPOTS},
    {"no-adaptive-spots", no_argument, nullptr, OPT_NO_ADAPTIVE_SPOTS},
    {"spot-false-pixels", required_argument, nullptr, OPT_SPOT_FALSE_PIXELS},
    {"spot-high-resolution", required_argument, nullptr, OPT_SPOT_RESOLUTION},
    {"spot-low-resolution", required_argument, nullptr, OPT_SPOT_LOW_RESOLUTION},
    {"max-spots", required_argument, nullptr, OPT_MAX_SPOTS},
    {"min-partiality", required_argument, nullptr, OPT_MIN_PARTIALITY},
    {"capture-uncertainty", required_argument, nullptr, OPT_CAPTURE_UNCERTAINTY},
    {"min-captured-fraction", required_argument, nullptr, OPT_MIN_CAPTURED_FRACTION},
    {"mosaicity", required_argument, nullptr, OPT_MOSAICITY},
    {"prediction-mosaicity", required_argument, nullptr, OPT_PREDICTION_MOSAICITY},
    {"min-image-cc", required_argument, nullptr, OPT_MIN_IMAGE_CC},
    {"host-memory", required_argument, nullptr, OPT_HOST_MEMORY},
    {"search-min-zeta", required_argument, nullptr, OPT_SEARCH_MIN_ZETA},
    {"scaling-iterations", required_argument, nullptr, OPT_SCALING_ITERATIONS},
    {"scaling-high-resolution", required_argument, nullptr, OPT_SCALING_HIGH_RESOLUTION},
    {"scaling-low-resolution", required_argument, nullptr, OPT_SCALING_LOW_RESOLUTION},
    {"background-clip", required_argument, nullptr, OPT_BACKGROUND_CLIP},
    {"background-radial", optional_argument, nullptr, OPT_BACKGROUND_RADIAL},
    {"resolution-cutoff", required_argument, nullptr, OPT_RESOLUTION_CUTOFF},
    {"resolution-cc-target", required_argument, nullptr, OPT_RESOLUTION_CC_TARGET},
    {"resolution-shells", required_argument, nullptr, OPT_RESOLUTION_SHELLS},
    {"report-resolution", required_argument, nullptr, OPT_REPORT_RESOLUTION},
    {"bandwidth", required_argument, nullptr, OPT_BANDWIDTH},
    {"integration-radius", required_argument, nullptr, OPT_INTEGRATION_RADIUS},
    {"adaptive-integration-radius", optional_argument, nullptr, OPT_ADAPTIVE_INTEGRATION_RADIUS},
    {"integration-stencil", required_argument, nullptr, OPT_INTEGRATION_STENCIL},
    {"background-trim", required_argument, nullptr, OPT_BACKGROUND_TRIM},
    {"overlap", required_argument, nullptr, OPT_OVERLAP},
    {"overlap-minpk", required_argument, nullptr, OPT_OVERLAP_MINPK},
    {"max-hkl", required_argument, nullptr, OPT_MAX_HKL},
    {"integration-high-resolution", required_argument, nullptr, OPT_INTEGRATION_HIGH_RES},
    {"integrator", required_argument, nullptr, OPT_INTEGRATOR},
    {"simple-stills", no_argument, nullptr, OPT_SIMPLE_STILLS},
    {"live-checkpoints", required_argument, nullptr, OPT_LIVE_CHECKPOINTS},
    {"live-final-full", no_argument, nullptr, OPT_LIVE_FINAL_FULL},
    {"detect-ice-rings", optional_argument, nullptr, OPT_DETECT_ICE_RINGS},
    {"index-ice-rings", optional_argument, nullptr, OPT_INDEX_ICE_RINGS},
    {"ice-min-score", required_argument, nullptr, OPT_ICE_MIN_SCORE},
    {"ice-min-spot-ratio", required_argument, nullptr, OPT_ICE_MIN_SPOT_RATIO},
    {"reject-outliers", required_argument, nullptr, OPT_REJECT_OUTLIERS},
    {nullptr, 0, nullptr, 0}
};

void trim_in_place(std::string &t) {
    size_t b = 0;
    while (b < t.size() && std::isspace(static_cast<unsigned char>(t[b]))) b++;
    size_t e = t.size();
    while (e > b && std::isspace(static_cast<unsigned char>(t[e - 1]))) e--;
    t = t.substr(b, e - b);
};

bool parse_float_strict(const std::string &t, float &out) {
    try {
        size_t idx = 0;
        out = std::stof(t, &idx);
        return idx == t.size();
    } catch (...) {
        return false;
    }
};

// Parse a required numeric option argument, optionally bounded to [min_value, max_value], or print a
// clear error and exit. getopt hands option arguments over as raw C strings; atoi()/atof() silently
// return 0 on non-numeric input (so a typo like "--min-pix-per-spot 2O" becomes 2 or 0) and std::sto*
// throws, which would terminate the program. This rejects non-numeric input, trailing garbage
// ("1.5foo"), integer overflow, and out-of-range values. T may be integral or floating-point; the
// bounds default to the full representable range (i.e. unbounded).
template <typename T>
T parse_number_arg(const char *arg, const char *option_name, Logger &logger,
                   T min_value = std::numeric_limits<T>::lowest(),
                   T max_value = std::numeric_limits<T>::max()) {
    std::string s = arg ? arg : "";
    trim_in_place(s);
    T value{};
    bool parsed = false;
    if (!s.empty()) {
        try {
            size_t idx = 0;
            if constexpr (std::is_integral_v<T>) {
                const long long v = std::stoll(s, &idx);
                value = static_cast<T>(v);
                parsed = (idx == s.size()) && (static_cast<long long>(value) == v);  // no overflow
            } else {
                value = static_cast<T>(std::stod(s, &idx));
                parsed = (idx == s.size());
            }
        } catch (...) {}
    }
    if (!parsed) {
        logger.Error("Invalid numeric value for {}: '{}'", option_name, arg ? arg : "<null>");
        print_usage();
        exit(EXIT_FAILURE);
    }
    if (value < min_value || value > max_value) {
        logger.Error("Value for {} out of range: {} (expected {} to {})",
                     option_name, value, min_value, max_value);
        print_usage();
        exit(EXIT_FAILURE);
    }
    return value;
}

// -s / -e: one value, or a comma-separated list with one value per sweep of a multi-sweep run. Every comma separates
// two entries and an empty entry is `empty_value`, the option's default: "5," is {5, default}, "," two defaults.
std::vector<int> parse_image_list(const char *arg, const char *option_name, Logger &logger, int empty_value) {
    const std::string s(arg);
    std::vector<int> out;
    size_t pos = 0;
    while (true) {
        const size_t comma = s.find(',', pos);
        const std::string item = s.substr(pos, comma == std::string::npos ? std::string::npos : comma - pos);
        out.push_back(item.empty() ? empty_value : parse_number_arg<int>(item.c_str(), option_name, logger, 0));
        if (comma == std::string::npos)
            return out;
        pos = comma + 1;
    }
}

// Thin unbounded wrappers for the existing floating-point call sites.
double parse_double_arg(const char *arg, const char *option_name, Logger &logger) {
    return parse_number_arg<double>(arg, option_name, logger);
}

float parse_float_arg(const char *arg, const char *option_name, Logger &logger) {
    return parse_number_arg<float>(arg, option_name, logger);
}

// --report-resolution <d_min>[,<d_max>], in A and in either order; d_max defaults to the run's own
// low-resolution limit. Report-only - see ScalingSettings::ReportResolutionRange_A.
ReportResolutionRange ParseReportResolution(const std::string &arg, const ScalingSettings &scaling,
                                            Logger &logger) {
    std::vector<double> v;
    std::stringstream ss(arg);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
        trim_in_place(tok);
        if (!tok.empty())
            v.push_back(parse_number_arg<double>(tok.c_str(), "--report-resolution", logger, 0.1, 100000.0));
    }
    if (v.empty() || v.size() > 2 || (v.size() == 2 && v[0] == v[1])) {
        logger.Error("--report-resolution expects d_min or d_min,d_max in A: '{}'", arg);
        print_usage();
        exit(EXIT_FAILURE);
    }
    ReportResolutionRange r;
    r.d_min = v.size() == 2 ? std::min(v[0], v[1]) : v[0];
    r.d_max = v.size() == 2 ? std::max(v[0], v[1])
              : scaling.GetLowResolutionLimit_A().value_or(std::numeric_limits<double>::infinity());
    return r;
}

bool parse_on_off(const char *arg, bool &out) {
    std::string s = arg ? arg : "";
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    if (s == "on" || s == "1" || s == "true" || s == "yes") {
        out = true;
        return true;
    }
    if (s == "off" || s == "0" || s == "false" || s == "no") {
        out = false;
        return true;
    }
    return false;
}

// Comma-separated numbers; empty where one of them is not a number.
std::vector<float> parse_comma_floats(const std::string &arg) {
    std::vector<float> out;
    std::stringstream ss(arg);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
        trim_in_place(tok);
        float v;
        if (!parse_float_strict(tok, v))
            return {};
        out.push_back(v);
    }
    return out;
}

std::optional<UnitCell> parse_unit_cell_arg(const char *arg) {
    if (!arg)
        return std::nullopt;

    std::string s(arg);


    trim_in_place(s);

    if (s.size() >= 2 && ((s.front() == '"' && s.back() == '"') || (s.front() == '\'' && s.back() == '\''))) {
        s = s.substr(1, s.size() - 2);
        trim_in_place(s);
    }

    std::vector<std::string> parts;
    parts.reserve(6);
    size_t start = 0;
    while (true) {
        size_t pos = s.find(',', start);
        if (pos == std::string::npos) {
            parts.push_back(s.substr(start));
            break;
        }
        parts.push_back(s.substr(start, pos - start));
        start = pos + 1;
    }

    if (parts.size() != 6)
        return std::nullopt;



    UnitCell uc{};
    if (!parse_float_strict(parts[0], uc.a)) return std::nullopt;
    if (!parse_float_strict(parts[1], uc.b)) return std::nullopt;
    if (!parse_float_strict(parts[2], uc.c)) return std::nullopt;
    if (!parse_float_strict(parts[3], uc.alpha)) return std::nullopt;
    if (!parse_float_strict(parts[4], uc.beta)) return std::nullopt;
    if (!parse_float_strict(parts[5], uc.gamma)) return std::nullopt;

    return uc;
}

std::optional<CrystalLattice> parse_lattice_arg(const char *arg) {
    if (!arg)
        return std::nullopt;

    std::string s(arg);
    trim_in_place(s);

    if (s.size() >= 2 && ((s.front() == '"' && s.back() == '"') || (s.front() == '\'' && s.back() == '\''))) {
        s = s.substr(1, s.size() - 2);
        trim_in_place(s);
    }

    std::vector<std::string> parts;
    parts.reserve(9);
    size_t start = 0;
    while (true) {
        size_t pos = s.find(',', start);
        if (pos == std::string::npos) {
            parts.push_back(s.substr(start));
            break;
        }
        parts.push_back(s.substr(start, pos - start));
        start = pos + 1;
    }

    if (parts.size() != 9)
        return std::nullopt;

    std::vector<float> vals(9);
    for (int i = 0; i < 9; i++) {
        if (!parse_float_strict(parts[i], vals[i]))
            return std::nullopt;
    }

    return CrystalLattice(vals);
}

// Shared offline-output settings for the _process.h5 / reflection writer, used by both the --scale
// path and the full-analysis path (each then sets its own space group and images-per-trigger).
void configure_offline_output(DiffractionExperiment &experiment, const std::string &output_prefix) {
    ApplyRugnuxExperimentDefaults(experiment);   // analysis policy shared with the viewer
    experiment.BitDepthImage(32).Compression(CompressionAlgorithm::BSHUF_LZ4);
    // Offline CLI: the operator chose the output path, so allow an absolute -o (the multi-user guard
    // that FilePrefix() applies is only for remotely-supplied prefixes in the broker/writer).
    experiment.FilePrefixTrusted(output_prefix);
    experiment.Mode(DetectorMode::Standard);   // full image analysis
    experiment.PixelSigned(true);
    experiment.OverwriteExistingFiles(true);
    experiment.SetFileWriterFormat(FileWriterFormat::NXmxLegacy);
    experiment.NumTriggers(1);
}

namespace {

    // The runs going on now, for SIGINT to cancel: several where the sweeps of a joint run are processed side
    // by side (at most MAX_SWEEPS_SIDE_BY_SIDE). Held by an ActiveProcess for as long as the run goes on.
    std::array<std::atomic<Rugnux *>, MAX_SWEEPS_SIDE_BY_SIDE> g_active_processes{};
    struct ActiveProcess {
        std::atomic<Rugnux *> *slot = nullptr;
        explicit ActiveProcess(Rugnux &process) {
            for (auto &s : g_active_processes) {
                Rugnux *none = nullptr;
                if (s.compare_exchange_strong(none, &process)) {
                    slot = &s;
                    return;
                }
            }
        }
        ~ActiveProcess() {
            if (slot)
                *slot = nullptr;
        }
    };

    // Exit status of a run that Ctrl+C cut short, as a shell reports SIGINT
    constexpr int EXIT_INTERRUPTED = 130;

    // --simulate-live: a stored sweep read as the collection it was while being written - image i is
    // read no earlier than (i + 1) frame times after the run began.
    std::chrono::microseconds simulated_frame_time{0};
    std::chrono::steady_clock::time_point simulated_start;

    template <class Reader>
    class SimulatedLive : public Reader {
    public:
        bool ReadRawImage(int64_t image_number, JFJochReaderRawImage &image) override {
            std::this_thread::sleep_until(simulated_start + simulated_frame_time * (image_number + 1));
            return Reader::ReadRawImage(image_number, image);
        }
    };

    // The terminal (see RugnuxConsole). Made first thing in RunRugnux; main uses it too, to close the
    // run on an error that escapes it. A run reaches it through RugnuxCli::console, which is its own where
    // it runs beside others; and the sink that puts the log's warnings on it (MakeConsoleSink).
    std::shared_ptr<RugnuxConsole> g_console;
    spdlog::sink_ptr g_console_sink;

    // Who made this, under what terms, and on whose shoulders - the GPL notice an interactive program
    // owes its user, and the credits the report repeats at its head - in a few lines. The version line
    // keeps the "Version X (git abcdef" form the battery reads off a bare invocation.
    void PrintBanner(RugnuxConsole &c) {
        c.Rule('=');
        c.Line(fmt::format(" rugnux  Version {}{}", jfjoch_version(),
                           jfjoch_git_sha1().empty() ? std::string()
                           : fmt::format(" (git {} {})", jfjoch_git_sha1().substr(0, 6), jfjoch_git_date())));
        c.Line(" Built with " + jfjoch_build_info(true));
        c.Line(" Copyright (C) 2019-2026 Paul Scherrer Institute. Free software under GPLv3,");
        c.Line(" with ABSOLUTELY NO WARRANTY. The methods and software rugnux builds on are");
        c.Line(" credited in ACKNOWLEDGEMENT.md, LICENSE and THIRD_PARTY_NOTICES.md.");
        c.Line(std::string(" ") + RUGNUX_CITATION);
        c.Rule('=');
    }

    std::string g_log_file;   // <prefix>_log.txt once it is open, empty while it is not
    char g_log_file_c[4096] = "";   // the same, for the crash handler, which cannot read a std::string

    void SetLogFile(const std::string &path) {
        g_log_file = path;
        std::snprintf(g_log_file_c, sizeof(g_log_file_c), "%s", path.c_str());
    }

    // The log file, handed to the system with every line. A run stopped from outside - by the kernel's
    // out-of-memory killer, most often - cannot say so itself; its log then ends at the last line it wrote,
    // not a buffer's worth of lines before it.
    class LogFileSink : public spdlog::sinks::base_sink<std::mutex> {
    public:
        explicit LogFileSink(const std::string &path) { file.open(path, /*truncate=*/true); }
    protected:
        void sink_it_(const spdlog::details::log_msg &msg) override {
            spdlog::memory_buf_t text;
            formatter_->format(msg, text);
            file.write(text);
            file.flush();
        }
        void flush_() override { file.flush(); }
    private:
        spdlog::details::file_helper file;
    };

    // The files of this run: named after the prefix and written since the run started.
    std::vector<std::string> WrittenFiles(const std::string &prefix, std::filesystem::file_time_type since) {
        namespace fs = std::filesystem;
        std::vector<std::string> out;
        if (prefix.empty())
            return out;
        const fs::path p(prefix);
        const fs::path dir = p.parent_path().empty() ? fs::path(".") : p.parent_path();
        const std::string base = p.filename().string();
        std::error_code ec;
        for (const auto &e : fs::directory_iterator(dir, ec)) {
            const std::string name = e.path().filename().string();
            // <prefix>_<anything>, or <prefix> with one of the extensions rugnux writes - not any file
            // that starts with the prefix, which would catch "p.txt" a user sent the terminal to.
            const std::string rest = name.size() > base.size() && name.compare(0, base.size(), base) == 0
                                     ? name.substr(base.size()) : std::string();
            if (rest.empty() || (rest[0] != '_' && rest != ".mtz" && rest != ".cif" && rest != ".hkl"
                                 && rest != ".ins" && rest != ".poni" && rest != ".json"))
                continue;
            std::error_code ec2;
            if (e.is_regular_file(ec2) && e.last_write_time(ec2) >= since)
                out.push_back(name);
        }
        std::sort(out.begin(), out.end());
        return out;
    }

    // The last lines of every run: the files written, the time it took, and what to send with a question.
    void PrintClosing(RugnuxConsole &c, const std::string &prefix, std::filesystem::file_time_type since,
                      double wall_s) {
        const auto written = WrittenFiles(prefix, since);
        std::string files;
        for (const auto &f : written)
            files += (files.empty() ? "" : "  ") + f;
        if (!files.empty())
            c.Field("Files", files);
        c.Field("Wall time", fmt::format("{:.2f} s", wall_s));
        c.Rule('=');
        const std::string report_name = std::filesystem::path(prefix + "_report.txt").filename().string();
        const bool has_report = std::find(written.begin(), written.end(), report_name) != written.end();
        const std::string report = prefix + "_report.txt";
        if (has_report || !g_log_file.empty())
            c.Line(fmt::format(" With any question about this run, send {}.",
                               has_report && !g_log_file.empty() ? report + " and " + g_log_file
                               : has_report ? report : g_log_file));
    }

    // The end of an MX run: the verdict and the report's own one-line facts, then the closing lines.
    void PrintSummary(RugnuxConsole &c, const ReportDocument &doc, const std::string &prefix,
                      std::filesystem::file_time_type since, double wall_s) {
        c.Rule('=');
        if (!doc.verdict.empty())
            c.Field("Result", doc.verdict + ": " + doc.verdict_text);
        for (const auto &[label, value] : doc.summary_rows)
            if (label == "Space group" || label == "Unit cell" || label == "Resolution"
                || label == "Completeness" || label == "Signal" || label == "Anomalous" || label == "Advice")
                c.Field(label, value);
        PrintClosing(c, prefix, since, wall_s);
    }

    // A run that ends on an error, from wherever it exits: the step it was in is closed as failed.
    void CloseConsoleOnExit() {
        if (!g_console || !g_console->StepOpen())
            return;
        g_console->Fail();
        g_console->Rule('=');
        g_console->Line(fmt::format(" Stopped on an error after {:.2f} s.{}", g_console->Elapsed(),
                                  g_log_file.empty() ? std::string()
                                  : " With any question about this run, send " + g_log_file + "."));
    }
    void handle_sigint(int) {
        for (auto &s : g_active_processes)
            if (auto *p = s.load())
                p->Cancel();
    }

    // argv as one line, echoed at the top of the run and recorded in the results report. An argument
    // that would not survive being pasted back into a shell is single-quoted, so a file prefix with a
    // space in it comes back as the one argument it was.
    std::string JoinCommandLine(int argc, char **argv) {
        std::string out;
        for (int i = 0; i < argc; i++) {
            if (i > 0)
                out += ' ';
            const std::string arg = argv[i];
            if (arg.find_first_of(" \t\n'\"\\$`*?()[]{}<>|&;#~") == std::string::npos) {
                out += arg;
                continue;
            }
            out += '\'';
            for (char c : arg) {
                if (c == '\'')
                    out += "'\\''";
                else
                    out += c;
            }
            out += '\'';
        }
        return out;
    }

    // The input as found on disk, for the reflection files to name: its absolute path, and its size and
    // modification time - an identifier that tells two files of one name apart without reading the
    // data, which can run to terabytes. For an HDF5 data set it is the master file's.
    void DescribeInput(const std::string &input_file, OutputProvenance &out) {
        std::error_code ec;
        const std::filesystem::path path = std::filesystem::absolute(input_file, ec);
        if (ec || !std::filesystem::exists(path, ec))
            return;
        out.input_file = path.lexically_normal().string();
        const auto size = std::filesystem::is_regular_file(path, ec) ? std::filesystem::file_size(path, ec)
                                                                      : std::uintmax_t{0};
        const auto modified = std::filesystem::last_write_time(path, ec);
        if (ec)
            return;
        // file_clock to system_clock through "now" on both, to the second.
        const auto sys = std::chrono::floor<std::chrono::seconds>(
                modified - std::filesystem::file_time_type::clock::now() + std::chrono::system_clock::now());
        out.input_identity = (size > 0 ? fmt::format("{} bytes, ", size) : std::string())
                             + "modified " + time_UTC(sys);
    }

    // Running out of host memory ends a run with an exception that names only what failed in C++ terms -
    // std::bad_alloc, a vector past its maximum size, a thread that could not get its stack - which
    // does not tell the user what to do. The data set is not at fault; the machine is too small for it.
    std::string FailureText(const std::exception &e) {
        const auto *sys = dynamic_cast<const std::system_error *>(&e);
        const auto *jf = dynamic_cast<const JFJochException *>(&e);
        const bool out_of_memory = dynamic_cast<const std::bad_alloc *>(&e) != nullptr
                || dynamic_cast<const std::length_error *>(&e) != nullptr
                || (sys != nullptr && sys->code() == std::errc::resource_unavailable_try_again)
                || (jf != nullptr && jf->Category() == JFJochExceptionCategory::MemAllocFailed);
        if (!out_of_memory)
            return e.what();
        return fmt::format("out of host memory ({}) - the process held up to {:.1f} GB of the {:.1f} GB this machine "
                           "gives it; this data set needs more RAM than is available", e.what(), PeakResidentGB(),
                           get_host_total_memory() / 1e9);
    }

    // An exception that no step caught - one leaving a worker thread - ends the process through std::terminate,
    // which says nothing in the log. Say what it was first.
    [[noreturn]] void TerminateWithMessage() {
        std::string what = "an unknown exception";
        if (const auto error = std::current_exception()) {
            try {
                std::rethrow_exception(error);
            } catch (const std::exception &e) {
                what = FailureText(e);
            } catch (...) {
            }
        } else
            what = "std::terminate called without an exception";
        Logger("rugnux").Error("Stopped by an error in a worker thread: {}", what);
        std::abort();
    }

#ifndef _WIN32
    // A crash ends the process before anything can be logged in the ordinary way: write, with what a signal
    // handler may call, what happened - on the terminal and at the end of the log - and end as it would have.
    void WriteText(int fd, const char *text) {
        if (fd >= 0 && write(fd, text, std::strlen(text)) < 0)
            return;
    }

    void HandleCrash(int sig) {
        const char *what = sig == SIGSEGV ? "a segmentation fault" : sig == SIGBUS ? "a bus error"
                           : sig == SIGFPE ? "a floating-point exception" : "an illegal instruction";
        const int log = g_log_file_c[0] != '\0' ? open(g_log_file_c, O_WRONLY | O_APPEND) : -1;
        for (const int fd : {STDERR_FILENO, log}) {
            WriteText(fd, "\nrugnux crashed with ");
            WriteText(fd, what);
            WriteText(fd, ". This is a defect of rugnux, not of the data");
            if (log >= 0) {
                WriteText(fd, ": please report it with the log ");
                WriteText(fd, g_log_file_c);
            }
            WriteText(fd, ".\n");
        }
        if (log >= 0)
            close(log);
        signal(sig, SIG_DFL);
        raise(sig);
    }
#endif

    void InstallFailureHandlers() {
        std::set_terminate(TerminateWithMessage);
#ifndef _WIN32
        for (const int sig : {SIGSEGV, SIGBUS, SIGFPE, SIGILL})
            signal(sig, HandleCrash);
#endif
    }
}

namespace {
    // One input's run ended: what exit(EXIT_FAILURE) was where a command line ran one input only. A run of
    // several sweeps goes on with the next sweep; RunRugnux returns the code.
    struct RugnuxInputFailed { int code; };
    // What Parse and PrepareRugnuxInput return when the run goes on.
    constexpr int RUGNUX_CONTINUE = -1;

    // The run's spot resolution estimate from the images' own, as the image pass makes it
    // (JFJochReceiverPlots::GetResolutionEstimate): the median of those measured. --mode scale reads them from the
    // _process.h5.
    std::optional<float> SpotResolutionEstimate(std::vector<float> v) {
        std::erase_if(v, [](float x) { return !std::isfinite(x); });
        if (v.empty())
            return {};
        const size_t mid = v.size() / 2;
        std::ranges::nth_element(v, v.begin() + mid);
        return v[mid];
    }
}

// The command line as parsed, with what RunRugnux set up before it was parsed. The options are members so
// that the code reading and running one input (RugnuxInputRun) reads them by name, as it did when it was
// one function, and so that each sweep of a run of several is run from a copy of its own.
struct RugnuxCli {
    bool no_gpu;
    bool verbose = false;
    std::chrono::steady_clock::time_point invocation_start;
    RunProvenance provenance;
    std::string metal_device;
    std::filesystem::file_time_type files_since;
    std::shared_ptr<spdlog::sinks::dist_sink_mt> log_sinks;
    std::shared_ptr<spdlog::sinks::ringbuffer_sink_mt> early_log;
    Logger logger{"rugnux"};   // made after RunRugnux has routed every Logger to the log
    std::shared_ptr<RugnuxConsole> console = g_console;   // a run's own where it runs beside others

    std::string input_file;
    std::string output_prefix = "output";
    int nthreads = 0;   // 0 = auto: resolved to the CPUs the run may use after parsing (see below)
    int start_image = 0;
    int end_image = -1; // -1 indicates process until end
    int image_stride = 1;
    // -s / -e as a list, one value per sweep of a multi-sweep run; empty where a single value was given.
    std::vector<int> sweep_start_image, sweep_end_image;

    RugnuxMode mode = RugnuxMode::MX;   // --mode
    bool mode_given = false;
    std::string calibrant = "lab6";     // --calibrant
    CalibrationMethod calibration_method = CalibrationMethod::Rings;   // --calibration
    bool calibration_refine_tilt = true;   // --no-refine-tilt
    bool rotation_indexing = false;
    bool force_still = false;     // --force-still: process a rotation dataset as stills (indexing + scaling)
    // Set by any spot-finding option. The two-pass rotation first pass reuses the spots stored in the
    // file when it has them, so those options would otherwise not reach the pass that determines the
    // lattice - the setting would appear to do nothing at all on rotation data.
    bool rotation_postrefine_geometry = true;   // default on; --rotation-no-postrefine disables it
    std::optional<float> rotation_scale;        // --rotation-scale: asserted stage calibration
    // --oscillation, --rotation-axis: step (deg per image) and axis (as a master states it), in place of the file's
    std::optional<float> oscillation_deg;
    std::optional<Coord> rotation_axis;
    int rotation_indexing_image_count = RUGNUX_ROTATION_INDEXING_IMAGES;
    double prepass_fraction = 0.5;
    std::optional<int64_t> min_indexed_spots;   // --min-indexed-spots: spots on the lattice for a frame to count as indexed
    bool run_scaling = true;      // merge is on by default; --no-merge turns it off
    std::optional<bool> scale_fulls_arg;   // --scale-fulls / --no-scale-fulls; default on for rot3d
    bool write_process_h5_flag = false;    // --write-process-h5; also write _process.h5 when merging
    bool simulate_live = false;            // --simulate-live
    bool fast_live = false;                // --fast-live, with --simulate-live
    bool finalist_ledger_flag = false;     // --finalist-ledger; report-only symmetry evidence table
    std::optional<bool> detect_ice_rings;  // --detect-ice-rings[=on|off]; unset => use the dataset (file) value
    bool index_ice_rings = false;          // --index-ice-rings[=on|off]; index on the ice-band spots too
    std::optional<double> ice_min_score_arg;   // --ice-min-score: ice-presence gate on the measured score
    std::optional<double> ice_min_spot_ratio_arg;   // --ice-min-spot-ratio: the same gate on the spot channel
    std::optional<float> fft_min_unit_cell_A;   // --fft-min-unit-cell: shortest axis the FFT search accepts
    std::optional<float> min_q, max_q, q_spacing;   // azimuthal integration range / -q spacing (1/A)
    std::optional<int32_t> azimuthal_bins;          // --azimuthal-bins
    std::optional<int32_t> q_bin_count;             // --azim-q-bins
    std::optional<QBinSpacing> q_binning;           // --azim-q-binning
    std::optional<bool> polarization_correction;    // --polarization-correction (azimuthal integration)
    std::optional<bool> solid_angle_correction;     // --solid-angle-correction (azimuthal integration)
    std::optional<FlightPathMedium> flight_path;    // --flight-path (Bragg prediction)

    // Geometry overrides (default: keep the value stored in the input file)
    std::optional<float> beam_x, beam_y, detector_distance_mm, wavelength_A, rot1_rad, rot2_rad, rot3_rad, polarization_factor;
    // The input states no detector distance and none was given: the stills search decides it (with -C).
    bool detector_distance_unknown = false;
    std::optional<float> pixel_size_um, gain_per_photon, saturation_value;
    std::vector<xfel::Mask> extra_masks;      // --mask-good / --mask-bad
    std::string mask_file, mask_add_file;     // --mask / --mask-add: a TIFF, non-zero pixels masked
    bool detector_mirror_y = false;
    int64_t detector_quarter_turns = 0;
    std::optional<double> smooth_g_deg_arg;   // --smooth-g[=deg]; default 5 deg for rot3d, 0 (off) otherwise
    std::optional<double> relative_b_deg_arg; // --relative-b[=deg]; per-batch relative-B width, 0 (off) unless given
    bool no_scaling_corrections = false;   // --no-scaling-corrections: disable rot3d decay+absorption+modulation surfaces
    bool no_expected_variance_merge = false;  // --no-expected-variance-merge: restore observed-sigma stills merge weighting
    bool anomalous_mode = false;
    const gemmi::SpaceGroup *space_group = nullptr;
    std::optional<UnitCell> fixed_reference_unit_cell;
    bool unit_cell_typed = false;   // -C on the command line, not a cell a joint run hands a sweep
    std::optional<gemmi::CrystalSystem> fixed_lattice_system;   // from a -C cell without -S
    bool cell_from_file = false;    // --cell-from-file: the input file's cell / space group as -C / -S
    std::optional<int64_t> max_spot_count_override;
    float sigma_spot_finding = SpotFindingSettings{}.signal_to_noise_threshold;
    int64_t photon_count_threshold_spot_finding = SpotFindingSettings{}.photon_count_threshold;
    std::optional<int64_t> min_pix_per_spot;   // unset -> adaptive per image; a value -> fixed min-pix
    std::optional<bool> adaptive_spots;   // unset -> on, for both workflows
    float false_pixels_per_frame = SpotFindingSettings{}.false_pixels_per_frame;
    std::string ref_mtz;
    std::string ref_column;
    std::string free_flags_file;     // --free-flags: the R-free test set of this file, nothing else from it
    std::string crystfel_geometry;   // --crystfel-geometry: read the input as CrystFEL would with this geometry
    std::string model_pdb;           // --model: PDB to validate merged intensities against (R-free + maps)
    std::string mr_model;            // --mr: --model, placed by molecular replacement straight away
    bool refine_model = true;        // --no-refine: a placed model is refined unless it is given
    bool refine_solvent = false;     // --refine-solvent: the refinement builds waters and relabels ions
    std::vector<std::string> restraint_files;   // --restraints and the restraint files among the inputs
    RestraintDictionary restraints;             // read from them, over the embedded dictionary
    bool refine_score_only = false;  // --refine-score-only
    double refine_d_min = 0;         // --refine-d-min
    // --export-unmerged / --no-export-unmerged; not given: on for a rotation run, off for stills
    std::optional<bool> export_unmerged;
    bool export_unmerged_partials = false;  // --export-unmerged-partials: the same, one row per image
    bool export_observations = false;       // --export-observations: <prefix>_obs.mtz, stills diagnostic
    std::optional<double> stills_window_sigmas_arg;   // --stills-window-sigmas
    std::string stills_width_from;                    // --stills-width-from: a _process.h5 whose rocking width to use
    std::string dump_observations;   // diagnostic: dump unmerged -P rot3d fulls to this path
    std::optional<double> min_partiality_arg;   // --min-partiality; default per mode (RugnuxDefaultScalingSettings)
    std::optional<double> min_captured_fraction_arg;   // explicit --min-captured-fraction; default depends on rotation
    std::optional<double> capture_uncertainty_arg;   // explicit --capture-uncertainty; default depends on rot3d
    std::optional<double> forced_mosaicity_arg;      // diagnostic: fix the scaling mosaicity (deg) instead of the per-image seed
    std::optional<double> forced_prediction_mosaicity_arg;  // diagnostic: fix the PREDICTION mosaicity (deg), leaving the partiality on the per-image value
    double min_image_cc = 0.0;
    std::optional<double> search_min_zeta_arg;   // --search-min-zeta; rotation default below
    int64_t scaling_iter = 100;
    std::optional<CrystalLattice> forced_rotation_lattice;
    std::optional<double> background_clip_arg;         // --background-clip: background-ring high-side sigma clip
    std::optional<bool> background_radial_arg;         // set = force on/off, unset = auto (the default)
    std::optional<int> detect_beam_stop = RUGNUX_DETECT_BEAM_STOP_FRAMES;  // --detect-beam-stop[=N|off]; on by default
    bool mask_beam_stop = true;                // off with --detect-beam-stop=off: the frames are projected all the same
    bool beam_center_check = true;             // --beam-center-check[=off]; on by default
    std::optional<int> refine_geometry;   // --refine-geometry[=N]: stills global geometry-refinement pass
    bool refine_geometry_disabled = false; // --refine-geometry=off: opt out of the stills default-on
    bool refine_modules = true;            // placed where held-out spots say so; --panel-refine=off: as given
    bool force_modules = false;            // --panel-refine: every placeable module moved, no held-out tests
    bool module_diagnostics = false;       // --panel-refine=diagnose
    std::string module_geometry_file;      // --module-geometry <file>
    std::string module_placement_file;     // --module-placement <file.json>

    std::optional<float> bandwidth_fwhm; // relative FWHM of dlambda/lambda

    IndexingAlgorithmEnum indexing_algorithm = IndexingAlgorithmEnum::Auto;
    GeomRefinementAlgorithmEnum refinement_algorithm = GeomRefinementAlgorithmEnum::BeamCenter;

    std::optional<float> d_min_spot_finding;    // unset -> as far as the detector reaches
    // The low-resolution limit to apply: starts at the SpotFindingSettings default rather than restating
    // it, and --spot-low-resolution 0 resets it to unset, i.e. no limit at that end.
    std::optional<float> d_max_spot_finding = SpotFindingSettings{}.low_resolution_limit;
    std::optional<float> d_min_scale_merge;
    std::optional<float> d_max_scale_merge;   // --scaling-low-resolution; 0 removes the default limit
    std::optional<ResolutionCutoffMethod> resolution_cutoff_method;   // --resolution-cutoff cc-logistic|off
    std::optional<double> resolution_cc_target;                      // --resolution-cc-target
    std::optional<int> report_shell_count;                           // --resolution-shells
    std::optional<std::string> report_resolution_arg;                // --report-resolution
    std::optional<std::string> integration_radius_arg;
    // --adaptive-integration-radius: unset means the per-workflow default below (on for rotation).
    std::optional<bool> adaptive_integration_radius_arg;
    std::optional<std::string> integration_stencil_arg; // --integration-stencil: ring elongation, in sigma
    std::optional<double> background_trim_arg;         // --background-trim: background-ring trimmed-mean fraction
    std::optional<OverlapMode> overlap_arg;            // --overlap: treatment of shared signal pixels
    std::optional<double> overlap_minpk_arg;           // --overlap-minpk: XDS-like MINPK threshold
    std::optional<int64_t> max_hkl_arg;                // --max-hkl: half-width of the predicted hkl box
    std::optional<double> integration_d_min_arg;       // --integration-high-resolution; unset = detector reach
    std::optional<IntegratorMode> integrator_mode;     // --integrator boxsum|gaussian|empirical
    bool simple_stills_flag = false;                   // --simple-stills: disable the default stills partiality post-refinement
    std::vector<double> live_checkpoints;              // --live-checkpoints: --mode scale stills replayed as a live run
    bool live_final_full = false;                      // --live-final-full: that replay's merge after the last frame scales over the whole run
    std::optional<double> outlier_reject_nsigma;       // merge per-observation outlier rejection

    std::vector<std::string> input_files;
    // The input was a split description (RugnuxSplit.h): it named input_files, and puts their images into groups.
    std::optional<SplitDescription> split;
    ImageGroups image_groups;
    std::shared_ptr<const RugnuxModel> model;
    RugnuxSweepsMode sweeps_mode = RugnuxSweepsMode::Joint;   // --sweeps
    // A log file for the whole run is open already (--sweeps joint): an input's own is not opened over it.
    bool log_open = false;
    // A sweep of a joint run processed beside others (RunSweeps) takes a share of the machine: the image
    // workers it puts on a card (ProcessConfig::gpu_workers_per_card) and the host memory it plans against
    // (ProcessConfig::host_memory_budget_bytes). 0: as a run on its own. --host-memory sets the run's own.
    int gpu_workers_per_card = 0;
    size_t host_memory_budget_bytes = 0;
    // The host memory this run plans against: --host-memory (or a sweep's share of it), else the machine's default
    size_t HostMemoryBudget() const {
        return host_memory_budget_bytes > 0 ? host_memory_budget_bytes : DefaultHostMemoryBudget();
    }
    int32_t gpu_home_card = 0;   // ProcessConfig::gpu_home_card

    RugnuxCli(bool no_gpu_, std::chrono::steady_clock::time_point invocation_start_, RunProvenance provenance_,
              std::string metal_device_, std::filesystem::file_time_type files_since_,
              std::shared_ptr<spdlog::sinks::dist_sink_mt> log_sinks_,
              std::shared_ptr<spdlog::sinks::ringbuffer_sink_mt> early_log_)
        : no_gpu(no_gpu_), invocation_start(invocation_start_), provenance(std::move(provenance_)),
          metal_device(std::move(metal_device_)), files_since(files_since_), log_sinks(std::move(log_sinks_)),
          early_log(std::move(early_log_)) {}

    // The command line: RUGNUX_CONTINUE, or the exit code of a run that ends here.
    int Parse(int argc, char **argv);
    // --sweeps joint: the sweeps one dataset (RugnuxJointSweeps.h).
    int RunJointSweeps(const RugnuxSweepPlan &plan);
    // The runs of sweeps `ks` of a joint run, job(from, k) each, in order; see the definition.
    using SweepJob = std::function<JointMemberSweep(RugnuxCli &from, size_t k)>;
    void RunSweeps(const std::vector<size_t> &ks, const SweepJob &job,
                   const std::function<bool(size_t k, JointMemberSweep &run)> &ended);
    int sweeps_side_by_side = 1;   // how many RunSweeps runs at a time (SweepsSideBySide)
    // Each sweep of the command line, or its one input.
    int Run();
};

// One input - one sweep, or one stills run - read, set up and processed. Copied from the command line it
// belongs to, with its own input and output prefix.
struct RugnuxInputRun : RugnuxCli {
    explicit RugnuxInputRun(const RugnuxCli &cli) : RugnuxCli(cli) {}

    // Sweep k of several: its own -s / -e, where they were given as a list.
    void SweepImageRange(size_t k) {
        if (!sweep_start_image.empty())
            start_image = sweep_start_image[k];
        if (!sweep_end_image.empty())
            end_image = sweep_end_image[k];
    }

    // What PrepareRugnuxInput sets up and RunPreparedInput runs with.
    std::future<void> context_warmup;
    SimulatedLive<JFJochHDF5Reader> hdf5_reader;
    SimulatedLive<JFJochCBFReader> cbf_reader;
    SimulatedLive<JFJochMarCCDReader> marccd_reader;
    SimulatedLive<JFJochSMVReader> smv_reader;
    SimulatedLive<JFJochXFELReader> xfel_reader;
    SimulatedLive<JFJochXTCReader> xtc_reader;
    SimulatedLive<JFJochSFRMReader> sfrm_reader;
    std::unique_ptr<JFJochMultiReader> multi_reader;
    JFJochReader *reader_ptr = nullptr;
    std::shared_ptr<const JFJochReaderDataset> dataset;
    OutputProvenance output_provenance;
    DiffractionExperiment experiment;
    ProcessConfig config;
    std::optional<ProcessFileSink> sink;
    // The log file of this input, taken out of the log again once it is done.
    std::shared_ptr<spdlog::sinks::sink> log_file_sink;
    // One sweep of a joint run (--sweeps joint): processed as on its own, its result kept here and nothing
    // written.
    bool sweep_member = false;
    std::optional<ProcessResult> member_result;
    // The run from frames already integrated, made in place of this input's own (Rugnux::RunIntegrated): the joint
    // merge of the sweeps' fulls, or --mode scale on a rotation _process.h5.
    struct IntegratedRequest {
        std::vector<IntegrationOutcome> outcomes;
        CrystalLattice lattice;
        LatticeMessage lattice_type{};
        std::vector<SweepIce> ice;   // per sweep, the ice its run found
    };
    std::optional<IntegratedRequest> integrated_request;
    // What such a run adds to its result before anything is written (the joint merge: the sweeps' report keys,
    // the unmerged MTZ of its batches; --mode scale: the image counts of the run that integrated the frames).
    std::function<void(ProcessResult &)> integrated_finish;

    // The groups of the split description for the images of the run, in the order they are read: `first` the
    // first of them each input file holds, `datasets` the inputs' datasets (their storage cells and event codes).
    void AssignSplitGroups(const std::vector<int64_t> &first, int64_t images,
                           const std::vector<const JFJochReaderDataset *> &datasets) {
        std::vector<SplitImage> split_images(images);
        for (int64_t n = 0; n < images; n++) {
            SplitImage &x = split_images[n];
            x.file = std::upper_bound(first.begin(), first.end(), n) - first.begin() - 1;
            x.image = n - first[x.file];
            const JFJochReaderDataset &d = *datasets[std::min(x.file, datasets.size() - 1)];
            // One dataset for all files (a multi-reader's) is read by run image, one per file by its own.
            const size_t i = datasets.size() == 1 ? static_cast<size_t>(n) : static_cast<size_t>(x.image);
            if (i < d.storage_cell.size())
                x.cell = d.storage_cell[i];
            if (i < d.xfel_event_code.size())
                x.event_code = d.xfel_event_code[i];
        }
        try {
            image_groups = AssignGroups(*split, split_images);
        } catch (const std::runtime_error &e) {
            logger.Error("{}", e.what());
            throw RugnuxInputFailed{EXIT_FAILURE};
        }
        std::vector<int64_t> count(image_groups.names.size() + 1, 0);
        for (const int32_t g: image_groups.group)
            count[g < 0 ? image_groups.names.size() : g]++;
        for (size_t g = 0; g < image_groups.names.size(); g++)
            logger.Info("Split: group {} has {} images", image_groups.names[g], count[g]);
        logger.Info("Split: {} images are in no group", count.back());
        if (image_groups.names.empty()) {
            logger.Error("The split description puts no image into a group");
            throw RugnuxInputFailed{EXIT_FAILURE};
        }
    }

    // Reads the input and sets up the experiment and the run's configuration: RUGNUX_CONTINUE, or the
    // exit code of a mode that ends here (refine, azint, calibration, scale).
    int PrepareRugnuxInput();
    // Runs the input PrepareRugnuxInput set up and writes its files.
    int RunPreparedInput();
    int Process() {
        const int rc = PrepareRugnuxInput();
        return rc != RUGNUX_CONTINUE ? rc : RunPreparedInput();
    }
};

int RugnuxCli::Parse(int argc, char **argv) {
    if (argc == 1) {
        print_usage();
        exit(EXIT_FAILURE);
    }

    int opt;
    int option_index = 0;
    const char *short_opts = "vo:N:s:e:t:R::X:C:z:FAS:r:q:";

  while ((opt = getopt_long(argc, argv, short_opts, long_options, &option_index)) != -1) {
    switch (opt) {
        case 'o':
            output_prefix = optarg;
            break;
        case 'v':
            verbose = true;
            break;
        case 'N':
            nthreads = atoi(optarg);
            break;
        case 's': {
            const std::vector<int> v = parse_image_list(optarg, "-s", logger, 0);
            if (v.size() == 1)
                start_image = v[0];
            else
                sweep_start_image = v;
            break;
        }
        case 'e': {
            const std::vector<int> v = parse_image_list(optarg, "-e", logger, -1);
            if (v.size() == 1)
                end_image = v[0];
            else
                sweep_end_image = v;
            break;
        }
        case 't':
            image_stride = atoi(optarg);
            break;
        case 'R':
            if (rotation_indexing) {
                logger.Error("Rotation indexing already enabled");
                exit(EXIT_FAILURE);
            }
            rotation_indexing = true;
            if (optarg)
                rotation_indexing_image_count = atoi(optarg);

            break;
        case OPT_ROTATION_NO_POSTREFINE:
            rotation_postrefine_geometry = false;
            break;
        case OPT_PREPASS_FRACTION:
            prepass_fraction = parse_number_arg<double>(optarg, "--prepass-fraction", logger, 0.05, 1.0);
            break;
        case OPT_ROTATION_SCALE:
            rotation_scale = parse_number_arg<float>(optarg, "--rotation-scale", logger, 0.9f, 1.1f);
            break;
        case OPT_OSCILLATION:
            oscillation_deg = parse_float_arg(optarg, "--oscillation", logger);
            if (*oscillation_deg == 0.0f) {
                logger.Error("--oscillation is the angle the sample turns per image and cannot be 0");
                exit(EXIT_FAILURE);
            }
            break;
        case OPT_ROTATION_AXIS: {
            // x,y,z as a master file states its rotation axis, which is the vector the run reads
            const auto v = parse_comma_floats(optarg);
            if (v.size() != 3 || v[0] * v[0] + v[1] * v[1] + v[2] * v[2] == 0.0f) {
                logger.Error("Invalid --rotation-axis: expected x,y,z (3 numbers, comma-separated, not all 0). Got: {}",
                             optarg);
                exit(EXIT_FAILURE);
            }
            rotation_axis = Coord(v[0], v[1], v[2]);
            break;
        }
        case OPT_MIN_INDEXED_SPOTS:
            min_indexed_spots = parse_number_arg<int64_t>(optarg, "--min-indexed-spots", logger);
            break;
        case OPT_DETECT_BEAM_STOP:
            // Frames projected to find the shadow. The default is what the detection was validated
            // on; fewer leaves the background too sparsely counted to tell a shadow from noise.
            // off: no shadow is masked. The projection stays, for what else is read off it - the
            // beam-centre check, the polarization plane and the detector picture.
            mask_beam_stop = !optarg || std::string(optarg) != "off";
            detect_beam_stop = optarg && mask_beam_stop
                ? parse_number_arg<int>(optarg, "--detect-beam-stop", logger, 1, 1000000)
                : RUGNUX_DETECT_BEAM_STOP_FRAMES;
            break;
        case OPT_BEAM_CENTER_CHECK:
            beam_center_check = !optarg || std::string(optarg) != "off";
            break;
        case OPT_REFINE_GEOMETRY: {
            if (optarg && std::string(optarg) == "off") {
                refine_geometry = std::nullopt;
                refine_geometry_disabled = true;   // opt out of the stills default-on
                break;
            }
            // Positive frame count fed to the bundle adjust; upper-bounded so refine_frames * 50 in
            // RefineStillsGeometry cannot overflow int (1e6 is already far past any real dataset).
            refine_geometry = optarg
                ? parse_number_arg<int>(optarg, "--refine-geometry", logger, 1, 1000000)
                : RUGNUX_REFINE_GEOMETRY_FRAMES;
            break;
        }
        case OPT_REFINE_MODULES:
            if (optarg && std::string(optarg) != "diagnose" && std::string(optarg) != "off") {
                logger.Error("--panel-refine takes no value, =off or =diagnose, not {}", optarg);
                print_usage();
                exit(EXIT_FAILURE);
            }
            refine_modules = !optarg || std::string(optarg) != "off";
            force_modules = !optarg;
            module_diagnostics = optarg && std::string(optarg) == "diagnose";
            break;
        case OPT_MODULE_GEOMETRY:
            module_geometry_file = optarg;
            break;
        case OPT_MODULE_PLACEMENT:
            module_placement_file = optarg;
            break;
        case OPT_FORCE_ROTATION_LATTICE: {
            if (rotation_indexing) {
                logger.Error("Rotation indexing already enabled");
                exit(EXIT_FAILURE);
            }
            rotation_indexing = true;

            auto latt = parse_lattice_arg(optarg);
            if (!latt.has_value()) {
                logger.Error(
                    "Invalid rotation lattice. Expected: \"a0x,a0y,a0z,a1x,a1y,a1z,a2x,a2y,a2z\" (9 floats, comma-separated). Got: {}",
                    optarg ? optarg : "<null>");
                print_usage();
                exit(EXIT_FAILURE);
            }
            forced_rotation_lattice = latt;
            auto uc = latt->GetUnitCell();
            logger.Info(
                "Forced rotation lattice set: a={:.3f} b={:.3f} c={:.3f} alpha={:.3f} beta={:.3f} gamma={:.3f}",
                uc.a, uc.b, uc.c, uc.alpha, uc.beta, uc.gamma);
            break;
        }
        case 'X': {
            std::string alg = optarg ? optarg : "";
            std::transform(alg.begin(), alg.end(), alg.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });

            if (alg == "ffbidx")
                indexing_algorithm = IndexingAlgorithmEnum::FFBIDX;
            else if (alg == "fft")   // the algorithm: on the GPU where there is one, else on the CPU
                indexing_algorithm = get_gpu_count() > 0 ? IndexingAlgorithmEnum::FFT : IndexingAlgorithmEnum::FFTW;
            else if (alg == "cufft")
                indexing_algorithm = IndexingAlgorithmEnum::FFT;
            else if (alg == "fftw")
                indexing_algorithm = IndexingAlgorithmEnum::FFTW;
            else if (alg == "auto")
                indexing_algorithm = IndexingAlgorithmEnum::Auto;
            else if (alg == "none")
                indexing_algorithm = IndexingAlgorithmEnum::None;
            else {
                logger.Error("Invalid indexing algorithm: {}", alg);
                print_usage();
                exit(EXIT_FAILURE);
            }
            break;
        }
        case 'r': {
            std::string alg = optarg ? optarg : "";
            std::transform(alg.begin(), alg.end(), alg.begin(),
                           [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
            if (alg == "none")
                refinement_algorithm = GeomRefinementAlgorithmEnum::None;
            else if (alg == "beam_and_lattice")
                refinement_algorithm = GeomRefinementAlgorithmEnum::BeamCenter;
            else if (alg == "orientation")
                refinement_algorithm = GeomRefinementAlgorithmEnum::OrientationOnly;
            else if (alg == "flex" || alg == "multi")   // "multi" kept as a back-compat alias
                refinement_algorithm = GeomRefinementAlgorithmEnum::Flex;
            else {
                logger.Error("Invalid geom refinement algorithm: {}", alg);
                print_usage();
                exit(EXIT_FAILURE);
            }
            break;
        }
        case 'C': {
            auto uc = parse_unit_cell_arg(optarg);
            if (!uc.has_value()) {
                logger.Error(
                    "Invalid unit cell. Expected: \"a,b,c,alpha,beta,gamma\" (6 floats, comma-separated, no spaces). Got: {}",
                    optarg ? optarg : "<null>");
                print_usage();
                exit(EXIT_FAILURE);
            }
            fixed_reference_unit_cell = uc;
            unit_cell_typed = true;
            logger.Info(
                "Fixed reference unit cell set: a={:.3f} b={:.3f} c={:.3f} alpha={:.3f} beta={:.3f} gamma={:.3f}",
                uc->a, uc->b, uc->c, uc->alpha, uc->beta, uc->gamma);
            break;
        }
        case 'z':
            ref_mtz = optarg;
            break;
        case OPT_REFERENCE_COLUMN:
            ref_column = optarg;
            break;
        case OPT_FREE_FLAGS:
            free_flags_file = optarg;
            break;
        case OPT_MODEL:
            model_pdb = optarg;
            break;
        case OPT_CRYSTFEL_GEOMETRY:
            crystfel_geometry = optarg;
            break;
        case OPT_MR:
            mr_model = optarg;
            break;
        case OPT_NO_REFINE:
            refine_model = false;
            break;
        case OPT_REFINE_SOLVENT:
            refine_solvent = true;
            break;
        case OPT_NO_REFINE_SOLVENT:
            refine_solvent = false;
            break;
        case OPT_RESTRAINTS:
            restraint_files.emplace_back(optarg);
            break;
        case OPT_REFINE_SCORE_ONLY:
            refine_score_only = true;
            break;
        case OPT_REFINE_D_MIN:
            refine_d_min = parse_number_arg<double>(optarg, "--refine-d-min", logger, 0.1, 100.0);
            break;
        case OPT_SWEEPS:
            if (std::strcmp(optarg, "joint") == 0)
                sweeps_mode = RugnuxSweepsMode::Joint;
            else if (std::strcmp(optarg, "all") == 0)
                sweeps_mode = RugnuxSweepsMode::All;
            else if (std::strcmp(optarg, "separate") == 0)
                sweeps_mode = RugnuxSweepsMode::Separate;
            else {
                logger.Error("--sweeps expects joint, all or separate, not {}", optarg);
                exit(EXIT_FAILURE);
            }
            break;
        case OPT_EXPORT_UNMERGED:
            export_unmerged = true;
            break;
        case OPT_NO_EXPORT_UNMERGED:
            export_unmerged = false;
            break;
        case OPT_EXPORT_UNMERGED_PARTIALS:
            export_unmerged_partials = true;
            break;
        case OPT_EXPORT_OBSERVATIONS:
            export_observations = true;
            break;
        case OPT_STILLS_WINDOW_SIGMAS:
            stills_window_sigmas_arg = parse_double_arg(optarg, "--stills-window-sigmas", logger);
            break;
        case OPT_STILLS_WIDTH_FROM:
            stills_width_from = optarg;
            break;
        case OPT_DUMP_OBSERVATIONS:
            dump_observations = optarg;
            break;
        case 'F':
            indexing_algorithm = get_gpu_count() > 0 ? IndexingAlgorithmEnum::FFT : IndexingAlgorithmEnum::FFTW;
            break;
        case 'A':
            anomalous_mode = true;
            break;
        case 'S': {
            // Accept a space-group number ("96") or a Hermann-Mauguin symbol ("P43212", "P 43 21 2").
            // The symbol is kept as the group it names, not reduced to its number: a number can only
            // ever name the reference setting, so -S P1121 would silently become P 1 21 1.
            char *end = nullptr;
            const long as_number = strtol(optarg, &end, 10);
            space_group = (end != optarg && *end == '\0')
                ? gemmi::find_spacegroup_by_number(static_cast<int>(as_number))
                : gemmi::find_spacegroup_by_name(optarg);
            if (space_group == nullptr) {
                logger.Error("Unknown space group '{}' (use a number like 96 or a symbol like P43212)", optarg);
                exit(EXIT_FAILURE);
            }
            break;
        }
        case OPT_SPOT_SIGMA:
            sigma_spot_finding = parse_number_arg<float>(optarg, "--spot-sigma", logger, 1.0f);
            logger.Info("Noise threshold level for spot finding set to {:.2f} sigma", sigma_spot_finding);
            break;
        case OPT_SPOT_THRESHOLD:
            photon_count_threshold_spot_finding = parse_number_arg<int64_t>(optarg, "--spot-threshold", logger, 0);
            logger.Info("Photon-count threshold level for spot finding set to {:d}",
                        photon_count_threshold_spot_finding);
            break;
        case OPT_MIN_PIX_PER_SPOT:
            // Giving an explicit min-pix opts out of the per-image adaptive selection.
            min_pix_per_spot = parse_number_arg<int64_t>(optarg, "--min-pix-per-spot", logger, 1);
            logger.Info("Minimum pixels per spot fixed at {:d} (adaptive per-image min-pix off)", *min_pix_per_spot);
            break;
        case OPT_ADAPTIVE_SPOTS:
            adaptive_spots = true;
            logger.Info("Adaptive (self-calibrating) spot detection enabled");
            break;
        case OPT_NO_ADAPTIVE_SPOTS:
            adaptive_spots = false;
            logger.Info("Adaptive spot detection off: using the fixed --spot-threshold / --spot-sigma finder");
            break;
        case OPT_SPOT_FALSE_PIXELS:
            false_pixels_per_frame = parse_number_arg<float>(optarg, "--spot-false-pixels", logger, 1.0f);
            adaptive_spots = true;
            logger.Info("Adaptive spot detection: expected false pixels/frame set to {:.0f}", false_pixels_per_frame);
            break;
        case OPT_SPOT_LOW_RESOLUTION: {
            // Same shape as --spot-high-resolution below: 0 means "no limit at that end", expressed as
            // the unset optional the rest of the code understands.
            const auto d_max = parse_number_arg<float>(optarg, "--spot-low-resolution", logger, 0.0f);
            if (d_max > 0.0f) {
                d_max_spot_finding = d_max;
                logger.Info("Low resolution limit for spot finding set to {:.1f} A", d_max);
            } else {
                d_max_spot_finding.reset();
                logger.Info("No low resolution limit for spot finding");
            }
            break;
        }
        case OPT_SPOT_RESOLUTION: {
            // 0 has always meant "no limit" for this setting; keep that, but express it as the unset
            // optional the rest of the code understands. Passing the 0 through instead reached
            // ResolutionShells (via the spot plot), which rejects a zero d_min and threw away every image.
            const auto d_min = parse_number_arg<float>(optarg, "--spot-high-resolution", logger, 0.0f);
            if (d_min > 0.0f) {
                d_min_spot_finding = d_min;
                logger.Info("High resolution limit for spot finding set to {:.2f} A", d_min);
            } else {
                d_min_spot_finding.reset();
                logger.Info("No high resolution limit for spot finding: as far as the detector reaches");
            }
            break;
        }
        case OPT_MAX_SPOTS:
            max_spot_count_override = parse_number_arg<int64_t>(optarg, "--max-spots", logger, 1);
            break;
        case OPT_MODE: {
            const std::string m = optarg ? optarg : "";
            if (m == "mx") mode = RugnuxMode::MX;
            else if (m == "azint") mode = RugnuxMode::Azint;
            else if (m == "scale") mode = RugnuxMode::Scale;
            else if (m == "calibration") mode = RugnuxMode::Calibration;
            else if (m == "refine") mode = RugnuxMode::Refine;
            else {
                logger.Error("Invalid --mode: {} (expected mx|azint|scale|calibration|refine)", m);
                return 1;
            }
            mode_given = true;
            break;
        }
        case OPT_CALIBRANT:
            calibrant = optarg ? optarg : "";
            if (CalibrantRings(calibrant).empty()) {
                logger.Error("Unknown --calibrant: {} (expected {})", calibrant, CalibrantNameList());
                return 1;
            }
            break;
        case OPT_CALIBRATION:
            if (strcmp(optarg, "rings") == 0) calibration_method = CalibrationMethod::Rings;
            else if (strcmp(optarg, "spots") == 0) calibration_method = CalibrationMethod::Spots;
            else {
                logger.Error("Invalid --calibration: {} (expected rings|spots)", optarg);
                return 1;
            }
            break;
        case OPT_NO_REFINE_TILT:
            calibration_refine_tilt = false;
            break;
        case OPT_NO_MERGE:
            run_scaling = false;
            break;
        case OPT_CELL_FROM_FILE:
            cell_from_file = true;
            break;
        case OPT_SCALE_FULLS:
            scale_fulls_arg = true;
            break;
        case OPT_NO_SCALE_FULLS:
            scale_fulls_arg = false;
            break;
        case OPT_DETECT_ICE_RINGS:
            if (optarg == nullptr || strcmp(optarg, "on") == 0)
                detect_ice_rings = true;
            else if (strcmp(optarg, "off") == 0)
                detect_ice_rings = false;
            else {
                logger.Error("Invalid --detect-ice-rings value: {} (expected on|off)", optarg);
                print_usage();
                exit(EXIT_FAILURE);
            }
            break;
        case OPT_INDEX_ICE_RINGS:
            if (optarg == nullptr || strcmp(optarg, "on") == 0)
                index_ice_rings = true;
            else if (strcmp(optarg, "off") == 0)
                index_ice_rings = false;
            else {
                logger.Error("Invalid --index-ice-rings value: {} (expected on|off)", optarg);
                print_usage();
                exit(EXIT_FAILURE);
            }
            break;
        case OPT_ICE_MIN_SCORE:
            ice_min_score_arg = parse_double_arg(optarg, "--ice-min-score", logger);
            break;
        case OPT_ICE_MIN_SPOT_RATIO:
            ice_min_spot_ratio_arg = parse_double_arg(optarg, "--ice-min-spot-ratio", logger);
            break;
        case OPT_WRITE_PROCESS_H5:
            write_process_h5_flag = true;
            break;
        case OPT_FINALIST_LEDGER:
            finalist_ledger_flag = true;
            break;
        case OPT_FAST_LIVE:
            fast_live = true;
            break;
        case OPT_SIMULATE_LIVE:
            simulate_live = true;
            simulated_frame_time = std::chrono::microseconds(
                    std::lround(1000.0 * parse_double_arg(optarg, "--simulate-live", logger)));
            break;
        case OPT_DEVELOPER:
            provenance.developer = true;
            break;
        case OPT_NO_GPU:   // acted on in main, before anything asks CUDA for the devices
            break;
        case OPT_SMOOTH_G:
            smooth_g_deg_arg = optarg ? parse_double_arg(optarg, "--smooth-g", logger) : SMOOTH_G_DEFAULT_DEG;
            break;
        case OPT_RELATIVE_B:
            relative_b_deg_arg = optarg ? parse_double_arg(optarg, "--relative-b", logger) : RELATIVE_B_DEFAULT_DEG;
            break;
        case OPT_NO_EXPECTED_VARIANCE_MERGE:
            no_expected_variance_merge = true;
            break;
        case OPT_NO_SCALING_CORRECTIONS:
            no_scaling_corrections = true;
            break;
        case OPT_MIN_PARTIALITY:
            min_partiality_arg = parse_double_arg(optarg, "--min-partiality", logger);
            break;
        case OPT_CAPTURE_UNCERTAINTY:
            capture_uncertainty_arg = parse_double_arg(optarg, "--capture-uncertainty", logger);
            break;
        case OPT_MIN_CAPTURED_FRACTION:
            min_captured_fraction_arg = parse_double_arg(optarg, "--min-captured-fraction", logger);
            break;
        case OPT_MOSAICITY:
            forced_mosaicity_arg = parse_double_arg(optarg, "--mosaicity", logger);
            break;
        case OPT_PREDICTION_MOSAICITY:
            forced_prediction_mosaicity_arg = parse_double_arg(optarg, "--prediction-mosaicity", logger);
            break;
        case OPT_INTEGRATION_RADIUS:
            integration_radius_arg = optarg;
            break;
        case OPT_ADAPTIVE_INTEGRATION_RADIUS:
            adaptive_integration_radius_arg = !optarg || std::string(optarg) != "off";
            break;
        case OPT_INTEGRATION_STENCIL:
            integration_stencil_arg = optarg;
            break;
        case OPT_BACKGROUND_TRIM:
            background_trim_arg = parse_double_arg(optarg, "--background-trim", logger);
            break;
        case OPT_OVERLAP:
            if (strcmp(optarg, "off") == 0) overlap_arg = OverlapMode::Off;
            else if (strcmp(optarg, "reject") == 0) overlap_arg = OverlapMode::Reject;
            else if (strcmp(optarg, "exclude") == 0) overlap_arg = OverlapMode::Exclude;
            else { logger.Error("--overlap expects off|reject|exclude"); return 1; }
            break;
        case OPT_OVERLAP_MINPK:
            overlap_minpk_arg = parse_double_arg(optarg, "--overlap-minpk", logger);
            break;
        case OPT_MAX_HKL:
            max_hkl_arg = parse_number_arg<int64_t>(optarg, "--max-hkl", logger, 1, 511);
            break;
        case OPT_INTEGRATION_HIGH_RES:
            integration_d_min_arg = parse_double_arg(optarg, "--integration-high-resolution", logger);
            break;
        case OPT_BACKGROUND_RADIAL:
            if (optarg == nullptr || strcmp(optarg, "on") == 0)
                background_radial_arg = true;
            else if (strcmp(optarg, "off") == 0)
                background_radial_arg = false;
            else if (strcmp(optarg, "auto") == 0)
                background_radial_arg = std::nullopt;
            else {
                logger.Error("Invalid --background-radial value: {} (expected on|off|auto)", optarg);
                return 1;
            }
            break;
        case OPT_BACKGROUND_CLIP:
            background_clip_arg = parse_double_arg(optarg, "--background-clip", logger);
            break;
        case OPT_INTEGRATOR:
            if (strcmp(optarg, "boxsum") == 0) integrator_mode = IntegratorMode::BoxSum;
            else if (strcmp(optarg, "gaussian") == 0) integrator_mode = IntegratorMode::ProfileGaussian;
            else if (strcmp(optarg, "empirical") == 0) integrator_mode = IntegratorMode::ProfileEmpirical;
            else { logger.Error("--integrator expects boxsum|gaussian|empirical"); return 1; }
            break;
        case OPT_SIMPLE_STILLS:
            simple_stills_flag = true;
            break;
        case OPT_LIVE_CHECKPOINTS: {
            std::stringstream ss(optarg);
            std::string tok;
            while (std::getline(ss, tok, ','))
                live_checkpoints.push_back(parse_number_arg<double>(tok.c_str(), "--live-checkpoints", logger,
                                                                    0.01, 0.99));
            std::sort(live_checkpoints.begin(), live_checkpoints.end());
            break;
        }
        case OPT_LIVE_FINAL_FULL:
            live_final_full = true;
            break;
        case OPT_REJECT_OUTLIERS:
            outlier_reject_nsigma = parse_double_arg(optarg, "--reject-outliers", logger);
            break;
        case OPT_MIN_IMAGE_CC:
            min_image_cc = parse_double_arg(optarg, "--min-image-cc", logger);
            break;
        case OPT_HOST_MEMORY:
            host_memory_budget_bytes = static_cast<size_t>(
                    parse_number_arg<double>(optarg, "--host-memory", logger, 0.1, 1e6) * 1e9);
            break;
        case OPT_SEARCH_MIN_ZETA:
            search_min_zeta_arg = parse_double_arg(optarg, "--search-min-zeta", logger);
            break;
        case OPT_SCALING_HIGH_RESOLUTION:
            d_min_scale_merge = parse_number_arg<float>(optarg, "--scaling-high-resolution", logger,
                                                       0.1f, 1000.0f);
            break;
        case OPT_SCALING_LOW_RESOLUTION:
            d_max_scale_merge = parse_number_arg<float>(optarg, "--scaling-low-resolution", logger,
                                                        0.0f, 100000.0f);
            break;
        case OPT_RESOLUTION_CUTOFF:
            if (strcmp(optarg, "cc-logistic") == 0)
                resolution_cutoff_method = ResolutionCutoffMethod::CCHalfLogistic;
            else if (strcmp(optarg, "off") == 0)
                resolution_cutoff_method = ResolutionCutoffMethod::Off;
            else {
                logger.Error("Invalid --resolution-cutoff value: {} (expected cc-logistic|off)", optarg);
                print_usage();
                exit(EXIT_FAILURE);
            }
            break;
        case OPT_RESOLUTION_CC_TARGET:
            resolution_cc_target = parse_double_arg(optarg, "--resolution-cc-target", logger);
            break;
        case OPT_REPORT_RESOLUTION:
            report_resolution_arg = optarg;
            break;
        case OPT_RESOLUTION_SHELLS:
            report_shell_count = atoi(optarg);
            if (report_shell_count.value() < 1) {
                logger.Error("Invalid --resolution-shells value: {} (must be >= 1)", report_shell_count.value());
                exit(EXIT_FAILURE);
            }
            break;
        case OPT_FORCE_STILL:
            force_still = true;
            break;
        case 'q':
            q_spacing = atof(optarg);
            break;
        case OPT_AZIM_MIN_Q:
            min_q = atof(optarg);
            break;
        case OPT_AZIM_MAX_Q:
            max_q = atof(optarg);
            break;
        case OPT_AZIM_PHI_BINS:
            azimuthal_bins = atoi(optarg);
            break;
        case OPT_AZIM_Q_BINS:
            q_bin_count = atoi(optarg);
            break;
        case OPT_AZIM_Q_BINNING: {
            const std::string b = optarg ? optarg : "";
            if (b == "linear") q_binning = QBinSpacing::Linear;
            else if (b == "log10") q_binning = QBinSpacing::Log10;
            else {
                logger.Error("Invalid --azim-q-binning: {} (expected linear|log10)", b);
                return 1;
            }
            break;
        }
        case OPT_POLARIZATION_CORRECTION: {
            bool value;
            if (!parse_on_off(optarg, value)) {
                logger.Error("Invalid polarization correction value (expected on|off): {}", optarg);
                exit(EXIT_FAILURE);
            }
            polarization_correction = value;
            break;
        }
        case OPT_SOLID_ANGLE_CORRECTION: {
            bool value;
            if (!parse_on_off(optarg, value)) {
                logger.Error("Invalid solid angle correction value (expected on|off): {}", optarg);
                exit(EXIT_FAILURE);
            }
            solid_angle_correction = value;
            break;
        }
        case OPT_FLIGHT_PATH: {
            const std::string v = optarg;
            if (v == "air") flight_path = FlightPathMedium::Air;
            else if (v == "helium" || v == "he") flight_path = FlightPathMedium::Helium;
            else if (v == "vacuum") flight_path = FlightPathMedium::Vacuum;
            else {
                logger.Error("Invalid flight path (expected air|helium|vacuum): {}", optarg);
                exit(EXIT_FAILURE);
            }
            break;
        }
        case OPT_BEAM_X: beam_x = parse_float_arg(optarg, "--beam-x", logger); break;
        case OPT_BEAM_Y: beam_y = parse_float_arg(optarg, "--beam-y", logger); break;
        case OPT_DETECTOR_DISTANCE: detector_distance_mm = parse_float_arg(optarg, "--detector-distance", logger); break;
        case OPT_PIXEL_SIZE: pixel_size_um = parse_float_arg(optarg, "--pixel-size", logger); break;
        case OPT_GAIN: gain_per_photon = parse_float_arg(optarg, "--gain", logger); break;
        case OPT_SATURATION: saturation_value = parse_float_arg(optarg, "--saturation", logger); break;
        case OPT_MASK: mask_file = optarg; break;
        case OPT_MASK_ADD: mask_add_file = optarg; break;
        case OPT_MASK_GOOD:
        case OPT_MASK_BAD: {
            // [<file>:]<dataset>[@<bits>]: the dataset is an HDF5 path (it starts with /), the file is what
            // comes before the last colon in front of it; no file - the data files themselves.
            std::string arg = optarg;
            std::optional<uint32_t> bits;
            if (const auto at = arg.rfind('@'); at != std::string::npos) {
                try {
                    bits = static_cast<uint32_t>(std::stoul(arg.substr(at + 1), nullptr, 0));
                } catch (...) {
                    bits = 0;
                }
                arg = arg.substr(0, at);
            }
            xfel::Mask m;
            const auto colon = arg.rfind(":/");
            m.file = colon == std::string::npos ? "" : arg.substr(0, colon);
            m.data = colon == std::string::npos ? arg : arg.substr(colon + 1);
            if (m.data.empty() || m.data[0] != '/' || (bits && *bits == 0)) {
                logger.Error("{} takes [<file>:]<dataset>[@<bits>], e.g. mask.h5:/mask or /entry_1/data_1/mask@0xfeff",
                             opt == OPT_MASK_GOOD ? "--mask-good" : "--mask-bad");
                exit(EXIT_FAILURE);
            }
            if (opt == OPT_MASK_GOOD) {
                if (bits)
                    m.good = *bits;
                else
                    m.nonzero_good = true;
            } else
                m.bad = bits.value_or(0xffffffffu);
            extra_masks.push_back(m);
            break;
        }
        case OPT_WAVELENGTH: {
            // Guard > 0: wavelength is used as a divisor (WVL_1A_IN_KEV / wavelength) below, and a 0
            // would produce a non-finite incident energy that throws unguarded and aborts the process.
            float w = parse_float_arg(optarg, "--wavelength", logger);
            if (!(w > 0.0f)) {
                logger.Error("Invalid wavelength (must be > 0 A): {}", optarg);
                exit(EXIT_FAILURE);
            }
            wavelength_A = w;
            break;
        }
        case OPT_ROT1: rot1_rad = parse_float_arg(optarg, "--rot1", logger); break;
        case OPT_ROT2: rot2_rad = parse_float_arg(optarg, "--rot2", logger); break;
        case OPT_ROT3: rot3_rad = parse_float_arg(optarg, "--rot3", logger); break;
        case OPT_DETECTOR_MIRROR_Y: detector_mirror_y = true; break;
        case OPT_DETECTOR_QUARTER_TURNS:
            detector_quarter_turns = atoi(optarg);
            if (detector_quarter_turns < 0 || detector_quarter_turns > 3) {
                logger.Error("--detector-quarter-turns must be 0, 1, 2 or 3");
                return 1;
            }
            break;
        case OPT_FFT_MIN_UNIT_CELL:
            fft_min_unit_cell_A = parse_float_arg(optarg, "--fft-min-unit-cell", logger); break;
        case OPT_POLARIZATION: polarization_factor = parse_float_arg(optarg, "--polarization", logger); break;
        case OPT_SCALING_ITERATIONS:
            scaling_iter = atoi(optarg);
            if (scaling_iter <= 0) {
                logger.Error("Invalid scaling iteration count: {}", scaling_iter);
                exit(EXIT_FAILURE);
            }
            break;
        case OPT_BANDWIDTH:
            bandwidth_fwhm = atof(optarg);
            if (!(bandwidth_fwhm.value() >= 0.0f)) {
                logger.Error("Invalid bandwidth: {}", optarg);
                exit(EXIT_FAILURE);
            }
            break;

        default:
            print_usage();
            exit(EXIT_FAILURE);
    }
}

    if (force_still && (oscillation_deg || rotation_axis)) {
        logger.Error("--oscillation and --rotation-axis describe a rotation sweep; --force-still processes the "
                     "frames as stills: give one or the other");
        exit(EXIT_FAILURE);
    }
    // -S and -C together must describe one crystal: a cell the group's crystal system cannot have indexes
    // to no good solution, so the run is refused before it starts. Neither value is changed.
    if (space_group != nullptr && fixed_reference_unit_cell) {
        const IndexingSettings defaults;
        const std::string mismatch = CellGroupMismatch(*fixed_reference_unit_cell, *space_group,
                                                       defaults.GetUnitCellDistTolerance(),
                                                       defaults.GetUnitCellAngleTolerance_deg());
        if (!mismatch.empty()) {
            logger.Error("-S and -C do not fit together: -S {}. Correct the cell or the space group",
                         mismatch);
            exit(EXIT_FAILURE);
        }
    }

    input_files.assign(argv + optind, argv + argc);
    // The inputs in any order: an atomic model and a reflection file are told from the images by their contents
    // (RugnuxInputKind.h), and taken as --model and -z are - as the input of --mode refine, its reflections.
    try {
        RugnuxPositionalInputs split = SplitRugnuxInputs(input_files);
        // a model and reflections and no images: nothing to process but the refinement
        if (!mode_given && split.images.empty() && !split.reflections.empty()
            && (!split.model.empty() || !model_pdb.empty())) {
            logger.Info("A model and reflections and no images: --mode refine");
            mode = RugnuxMode::Refine;
        }
        restraint_files.insert(restraint_files.end(), split.restraints.begin(), split.restraints.end());
        if (!split.model.empty()) {
            if (!model_pdb.empty() || !mr_model.empty()) {
                logger.Error("Two models: {} and {}; give one", model_pdb.empty() ? mr_model : model_pdb, split.model);
                exit(EXIT_FAILURE);
            }
            model_pdb = split.model;
        }
        if (!split.reflections.empty()) {
            if (mode == RugnuxMode::Refine)
                split.images.insert(split.images.begin(), split.reflections);
            else if (!ref_mtz.empty()) {
                logger.Error("Two reference reflection files: {} and {}; give one", ref_mtz, split.reflections);
                exit(EXIT_FAILURE);
            } else
                ref_mtz = split.reflections;
        }
        input_files = std::move(split.images);
    } catch (const std::exception &e) {
        logger.Error("{}", e.what());
        exit(EXIT_FAILURE);
    }
    // A split description names the run's input files itself (docs/RUGNUX_SPLIT.md).
    if (std::any_of(input_files.begin(), input_files.end(),
                    [](const std::string &f) { return f.ends_with(".json"); })) {
        if (input_files.size() != 1) {
            logger.Error("A split description (.json) is the only image input: the files it names are the run's");
            exit(EXIT_FAILURE);
        }
        if (simulate_live) {
            logger.Error("A split description is read from stored files only, not followed live");
            exit(EXIT_FAILURE);
        }
        try {
            split = SplitDescription::Load(input_files[0]);
        } catch (const std::exception &e) {
            logger.Error("{}", e.what());
            exit(EXIT_FAILURE);
        }
        logger.Info("Split description {}: {} input file(s)", input_files[0], split->Files().size());
        input_files = split->Files();
    }
    if (input_files.empty()) {
        logger.Error("Input file not specified");
        print_usage();
        exit(EXIT_FAILURE);
    }
    // Inputs are files, never a directory: the shell expands a glob into the list, in the order it gives
    // (by name), and that order is the order the frames are read in.
    for (const auto &f: input_files)
        if (std::filesystem::is_directory(f)) {
            logger.Error("{} is a directory; give its files instead, e.g. rugnux [options] {}/*_master.h5 "
                         "(or {}/run*.h5, {}/*.cxi, {}/*.xtc). They are read in the order given", f, f, f, f, f);
            exit(EXIT_FAILURE);
        }
    if (input_files.size() > 1) {
        // Several files are one stills dataset (JFJochMultiReader.h for NXmx masters), or in --mode scale the
        // _process.h5 files of several stills runs, merged as one; every way of reading that is not a set of
        // stored files is refused here, before anything is opened.
        if (mode != RugnuxMode::MX && mode != RugnuxMode::Scale) {
            logger.Error("Several inputs are read together in --mode mx and --mode scale only");
            exit(EXIT_FAILURE);
        }
        if (simulate_live) {
            logger.Error("Several inputs are read together only from stored files, not followed live");
            exit(EXIT_FAILURE);
        }
    }

    if (!stills_width_from.empty() && mode != RugnuxMode::Scale) {
        logger.Error("--stills-width-from is for --mode scale");
        exit(EXIT_FAILURE);
    }
    if (!mr_model.empty() && mode != RugnuxMode::MX && mode != RugnuxMode::Scale) {
        logger.Error("--mr is for --mode mx and --mode scale");
        exit(EXIT_FAILURE);
    }
    if (!mr_model.empty() && !model_pdb.empty()) {
        logger.Error("--model and --mr both name the model; give one");
        exit(EXIT_FAILURE);
    }
    if (mode == RugnuxMode::Refine && model_pdb.empty()) {
        logger.Error("--mode refine refines a model: give it with --model");
        exit(EXIT_FAILURE);
    }
    // Read before anything runs: a file that holds no model ends the run here rather than after it.
    model.reset();
    if (const std::string path = mr_model.empty() ? model_pdb : mr_model; !path.empty()) {
        try {
            model = std::make_shared<const RugnuxModel>(ReadRugnuxModelFile(path));
        } catch (const std::exception &e) {
            logger.Error("Cannot read the model {}: {}", path, e.what());
            exit(EXIT_FAILURE);
        }
    }

    if (!restraint_files.empty()
        && (!model || !(mode == RugnuxMode::Refine
                        || ((mode == RugnuxMode::MX || mode == RugnuxMode::Scale) && refine_model))))
        logger.Warning("The restraint files are ignored: this run refines no model (no model given, --no-refine, "
                       "or a --mode without refinement)");
    for (const std::string &path : restraint_files) {
        try {
            std::ifstream f(path, std::ios::binary);
            if (!f)
                throw std::runtime_error("cannot open it");
            const std::string bytes((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
            const size_t first = restraints.monomers.size(), links = restraints.links.size(),
                         mods = restraints.modifications.size();
            ReadRestraintDictionary(GunzipIfCompressed(bytes), path, restraints);
            for (size_t i = first; i < restraints.monomers.size(); i++) {
                const gemmi::ChemComp &cc = restraints.monomers[i];
                logger.Info("Restraints {}: {}{} ({} atoms, {} bonds, {} angles, {} torsions, {} chiral volumes, "
                            "{} planes){}", path, cc.name,
                            InEmbeddedMonomerLibrary(cc.name) ? ", replacing the built-in dictionary's" : "",
                            cc.atoms.size(), cc.rt.bonds.size(), cc.rt.angles.size(), cc.rt.torsions.size(),
                            cc.rt.chirs.size(), cc.rt.planes.size(),
                            restraints.from_coordinates.count(cc.name)
                                ? "; a Chemical Component Dictionary entry: restrained to its ideal coordinates' "
                                  "bonds, angles and planes, no torsions or chiral volumes"
                                : "");
            }
            if (restraints.links.size() > links || restraints.modifications.size() > mods)
                logger.Info("Restraints {}: {} links, {} modifications", path, restraints.links.size() - links,
                            restraints.modifications.size() - mods);
        } catch (const std::exception &e) {
            logger.Error("Cannot read the restraints {}: {}", path, e.what());
            exit(EXIT_FAILURE);
        }
    }

    if (indexing_algorithm == IndexingAlgorithmEnum::FFT && get_gpu_count() == 0) {
        logger.Error("-X cuFFT runs on the GPU only, and {}; -X FFT or Auto index on the CPU",
                     no_gpu ? "--no-gpu is given" : "no GPU is visible");
        exit(EXIT_FAILURE);
    }

    return RUGNUX_CONTINUE;
}

int RugnuxInputRun::PrepareRugnuxInput() {
    input_file = input_files[0];

    // -N defaults to 0 = "use every CPU the run may use" (AvailableCpus); resolve it to a concrete count here so every mode
    // behaves the same. The scale/merge engines expand 0 on their own, but the per-image processing
    // loop (Rugnux) spawns exactly nthreads workers, so passing 0 there would spawn none and process
    // nothing - hence resolving it centrally rather than relying on each consumer.
    // Left to choose, a run on a machine of several sockets also keeps to the sockets its cards are on,
    // and takes their CPUs (ConfineToGpuPackages).
    // A sweep of a joint run is not: the joint run did that once, before its sweeps run side by side.
    const bool nthreads_auto = nthreads <= 0;
    std::vector<int> confined_cpus;
    if (nthreads_auto) {
        if (!sweep_member)
            confined_cpus = ConfineToGpuPackages(get_gpu_numa_nodes());
        nthreads = static_cast<int>(AvailableCpus());
    }

    // The log file, next to the outputs, and everything logged so far into it. A sweep of a joint run keeps
    // its name to itself: the run's (g_log_file) is the joint one.
    std::string log_file = g_log_file;
    if (!output_prefix.empty() && !log_open) {
        log_file = output_prefix + "_log.txt";
        try {
            auto file = std::make_shared<LogFileSink>(log_file);
            for (const auto &m : early_log->last_raw())
                file->log(m);
            log_sinks->add_sink(file);
            log_file_sink = file;
        } catch (const std::exception &e) {
            logger.Warning("The log file {} cannot be written: {}", log_file, e.what());
            log_file.clear();
        }
    }
    if (!sweep_member)
        SetLogFile(log_file);
    log_sinks->remove_sink(early_log);
    // An input that is not there, or that cannot be opened, is named here - before a reader turns it into an
    // error of its own format.
    for (const auto &f : input_files) {
        std::error_code ec;
        if (!std::filesystem::exists(f, ec)) {
            logger.Error("Input file {} does not exist", f);
            throw RugnuxInputFailed{EXIT_FAILURE};
        }
        if (std::filesystem::is_regular_file(f, ec) && !std::ifstream(f, std::ios::binary)) {
            logger.Error("Input file {} cannot be opened: {}", f, std::strerror(errno));
            throw RugnuxInputFailed{EXIT_FAILURE};
        }
    }
    if (!confined_cpus.empty()) {
        std::string list;   // "24-35,72-83"
        for (size_t i = 0; i < confined_cpus.size();) {
            size_t j = i;
            while (j + 1 < confined_cpus.size() && confined_cpus[j + 1] == confined_cpus[j] + 1)
                j++;
            list += (list.empty() ? "" : ",") + std::to_string(confined_cpus[i])
                    + (j > i ? "-" + std::to_string(confined_cpus[j]) : "");
            i = j + 1;
        }
        logger.Info("Threads: {} (the CPUs of the GPUs' sockets: {})", nthreads, list);
    } else
        logger.Info("Threads: {}{}", nthreads, nthreads_auto ? " (the CPUs this run may use)" : " (-N)");

    // --mode refine: the model against the structure factors given, nothing processed.
    if (mode == RugnuxMode::Refine) {
        if (host_memory_budget_bytes > 0) {   // as Rugnux sets them
            HostWorkerPool::Instance().SetBudget(host_memory_budget_bytes);
            HostWorkerPool::Instance().SetSize(
                    static_cast<size_t>(HOST_WORKER_POOL_FRACTION * static_cast<double>(host_memory_budget_bytes)));
        }
        console->Field("Input", input_file);
        console->Field("Output", log_file.empty() ? output_prefix + "_*"
                                                  : fmt::format("{}_*   (full log in {})", output_prefix, log_file));
        console->Rule('-');
        console->OnStep("Reading the reflections");
        RugnuxReflections data;
        try {
            data = ReadRugnuxReflectionFile(input_file);
        } catch (const std::exception &e) {
            logger.Error("Cannot read the reflections {}: {}", input_file, e.what());
            throw RugnuxInputFailed{EXIT_FAILURE};
        }
        console->OnStep(refine_score_only ? "Scoring the model" : "Refining the model");
        RefinementSettings settings;
        settings.nthreads = static_cast<size_t>(nthreads);
        settings.gpu = !no_gpu;
        settings.score_only = refine_score_only;
        settings.solvent = refine_solvent;
        settings.dictionary = restraints;
        const RefineOnlyResult refined = RunRefineOnly(std::move(data), model->structure, refine_d_min, settings,
                                                       logger);
        if (!refined.refinement.ok)
            logger.Error("Refinement did not run: {}", refined.refinement.failure_reason);
        console->OnStep("Writing files");
        provenance.wall_time_s = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - invocation_start).count();
        const ReportDocument doc = WriteRefineOutputs(refined, output_prefix, input_file, model_pdb, logger,
                                                      provenance);
        console->Finish();
        PrintSummary(*console, doc, output_prefix, files_since, provenance.wall_time_s);
        return refined.refinement.ok ? 0 : 1;
    }

    std::string input_list;
    for (const auto &f: input_files)
        input_list += (input_list.empty() ? "" : ", ") + f;
    console->Field("Input", input_files.size() == 1 ? input_file
                                                    : fmt::format("{} ({} inputs read as one stills run)",
                                                                  input_list, input_files.size()));
    console->Field("Output", log_file.empty() ? output_prefix + "_*"
                                              : fmt::format("{}_*   (full log in {})", output_prefix, log_file));
    // Said before the run rather than after it: the GPUs are what makes rugnux fast, and a machine
    // that turns out to have none - a driver mismatch, a CUDA_VISIBLE_DEVICES left over from another
    // job - is worth knowing about while there is still time to stop and fix it.
    console->Field("Compute", no_gpu ? fmt::format("CPU only (--no-gpu), {} threads", nthreads)
            : provenance.gpu_count > 0
            ? fmt::format("{}, {} threads", provenance.gpu_description, nthreads)
            : !metal_device.empty()
            ? fmt::format("{} CPU threads, Bragg integration on {} (Metal)", nthreads, metal_device)
            : fmt::format("no GPU visible - {} CPU threads, which is much slower", nthreads));
    console->Rule('-');

    // The CUDA contexts, off the critical path: created one after another at start-up, they cost a fifth of a
    // second per card before the run began.
    context_warmup = std::async(std::launch::async, create_gpu_contexts, 0);

    // 1. Read Input File. An HDF5 master, one PILATUS miniCBF frame, or one marCCD frame - naming
    // any frame of a sweep reads the whole sweep, which is how these are archived and how a user
    // thinks of them.
    console->OnStep("Reading input");
    // Which format this is. Asked INSIDE the try: these open and read the file, and an input the program
    // cannot read has to come out as the message below, not as an unhandled exception with nothing
    // printed at all.
    bool input_is_cbf = false, input_is_marccd = false, input_is_smv = false, input_is_crystfel = false;
    bool input_is_cxi = false, input_is_xtc = false, input_is_panel_table = false, input_is_sfrm = false;
    bool cbf_counts_in_adu = false;
    try {
        // Every input is the format the first one is.
        const auto all_inputs = [this](auto can_read) {
            return std::all_of(input_files.begin(), input_files.end(), can_read);
        };
        const auto refuse_mixed = [&]() {
            logger.Error("The inputs are not all of one format; several inputs must be files of the same "
                         "kind - Jungfraujoch/NXmx masters, SACLA HDF5, CXI or XTC");
            throw RugnuxInputFailed{EXIT_FAILURE};
        };
        const auto is_foreign = [](const std::string &f) {
            return JFJochXFELReader::CanReadPanelTable(f) || JFJochXFELReader::CanReadCXI(f) || JFJochXTCReader::CanRead(f);
        };
        input_is_crystfel = !crystfel_geometry.empty();
        // --mode scale reads the first of several _process.h5 files here, and the others with its reflections.
        if (input_files.size() > 1 && mode != RugnuxMode::Scale && !input_is_crystfel && !is_foreign(input_file)) {
            input_is_cbf = JFJochCBFReader::CanRead(input_file);
            input_is_marccd = !input_is_cbf && JFJochMarCCDReader::CanRead(input_file);
            input_is_smv = !input_is_cbf && !input_is_marccd && JFJochSMVReader::CanRead(input_file);
            input_is_sfrm = !input_is_cbf && !input_is_marccd && !input_is_smv && JFJochSFRMReader::CanRead(input_file);
            const bool frames = input_is_cbf || input_is_marccd || input_is_smv || input_is_sfrm;
            // One frame of a CBF, marCCD or SMV sweep names the whole sweep. Several sweeps are one run
            // only as stills (--force-still).
            if (frames && !force_still) {
                logger.Error("{} is one frame of a sweep, which names the whole sweep: give just one of its "
                             "frames", input_file);
                throw RugnuxInputFailed{EXIT_FAILURE};
            }
            // Every input of the format of the first.
            if (!all_inputs([&](const std::string &f) {
                    const bool cbf = JFJochCBFReader::CanRead(f);
                    const bool marccd = !cbf && JFJochMarCCDReader::CanRead(f);
                    const bool smv = !cbf && !marccd && JFJochSMVReader::CanRead(f);
                    const bool sfrm = !cbf && !marccd && !smv && JFJochSFRMReader::CanRead(f);
                    return !is_foreign(f) && cbf == input_is_cbf && marccd == input_is_marccd && smv == input_is_smv
                           && sfrm == input_is_sfrm; }))
                refuse_mixed();
            std::vector<std::unique_ptr<JFJochReader>> inputs;
            for (const auto &f: input_files) {
                try {
                    if (input_is_cbf) {
                        auto r = std::make_unique<JFJochCBFReader>();
                        r->ReadFiles(f, true);
                        // A CBF is in detector units where it is a full imgCIF that names a CCD.
                        cbf_counts_in_adu = r->CountsInADU();
                        inputs.push_back(std::move(r));
                    } else if (input_is_marccd) {
                        auto r = std::make_unique<JFJochMarCCDReader>();
                        r->ReadFiles(f, true);
                        inputs.push_back(std::move(r));
                    } else if (input_is_smv) {
                        auto r = std::make_unique<JFJochSMVReader>();
                        r->ReadFiles(f, true);
                        inputs.push_back(std::move(r));
                    } else if (input_is_sfrm) {
                        auto r = std::make_unique<JFJochSFRMReader>();
                        r->ReadFiles(f, true);
                        inputs.push_back(std::move(r));
                    } else {
                        auto r = std::make_unique<JFJochHDF5Reader>();
                        r->ReadFile(f);
                        inputs.push_back(std::move(r));
                    }
                } catch (const std::exception &e) {
                    logger.Error("{} cannot be read: {}", f, e.what());
                    throw RugnuxInputFailed{EXIT_FAILURE};
                }
            }
            multi_reader = std::make_unique<JFJochMultiReader>(std::move(inputs), force_still);
            for (size_t k = 0; k < input_files.size(); k++)
                logger.Info("Input {}: {} images from {}, images {}-{} of the run", k + 1,
                            multi_reader->ImagesInInput(k), input_files[k], multi_reader->FirstImage(k),
                            multi_reader->FirstImage(k) + static_cast<int64_t>(multi_reader->ImagesInInput(k)) - 1);
            reader_ptr = multi_reader.get();
        } else {
            input_is_panel_table = !input_is_crystfel && JFJochXFELReader::CanReadPanelTable(input_file);
            input_is_cxi = !input_is_crystfel && !input_is_panel_table && JFJochXFELReader::CanReadCXI(input_file);
            if ((input_is_panel_table && !all_inputs(JFJochXFELReader::CanReadPanelTable))
                || (input_is_cxi && !all_inputs(JFJochXFELReader::CanReadCXI)))
                refuse_mixed();
            if (!extra_masks.empty() && !input_is_crystfel && !input_is_panel_table && !input_is_cxi) {
                logger.Error("--mask-good and --mask-bad are for HDF5/CXI stills (SACLA, CXI or --crystfel-geometry "
                             "input); {} is not one", input_file);
                throw RugnuxInputFailed{EXIT_FAILURE};
            }
            xfel_reader.ExtraMasks(extra_masks);
            if (input_is_crystfel) {
                xfel_reader.ReadFiles(input_files, crystfel_geometry);
                reader_ptr = &xfel_reader;
                if (!xfel_reader.HasPhotonEnergy() && !wavelength_A) {
                    logger.Error("Nothing read states the photon energy of {}; give it with --wavelength", input_file);
                    throw RugnuxInputFailed{EXIT_FAILURE};
                }
                logger.Info("Read {} frames from {} files with the CrystFEL geometry {}",
                            xfel_reader.GetNumberOfImages(), input_files.size(), crystfel_geometry);
            } else if (input_is_panel_table) {
                xfel_reader.ReadPanelTable(input_files);
                reader_ptr = &xfel_reader;
                logger.Info("Read {} frames from {} HDF5 files placed by their /metadata panel table", xfel_reader.GetNumberOfImages(), input_files.size());
            } else if (input_is_cxi) {
                xfel_reader.ReadCXI(input_files);
                reader_ptr = &xfel_reader;
                logger.Info("Read {} frames from {} CXI files", xfel_reader.GetNumberOfImages(), input_files.size());
            } else if (const auto refusal = JFJochXFELReader::CXIRefusal(input_file)) {
                logger.Error("{}", *refusal);
                throw RugnuxInputFailed{EXIT_FAILURE};
            }
            input_is_cbf = !reader_ptr && JFJochCBFReader::CanRead(input_file);
            input_is_marccd = !reader_ptr && !input_is_cbf && JFJochMarCCDReader::CanRead(input_file);
            input_is_smv = !reader_ptr && !input_is_cbf && !input_is_marccd && JFJochSMVReader::CanRead(input_file);
            input_is_sfrm = !reader_ptr && !input_is_cbf && !input_is_marccd && !input_is_smv
                            && JFJochSFRMReader::CanRead(input_file);
            input_is_xtc = !reader_ptr && !input_is_cbf && !input_is_marccd && !input_is_smv && !input_is_sfrm
                           && JFJochXTCReader::CanRead(input_file);
            // An empty file that is not a frame of a series is no format at all, and the last reader asked (HDF5)
            // said so as an HDF5 error.
            if (std::error_code ec; !reader_ptr && !input_is_cbf && !input_is_marccd && !input_is_smv
                                    && !input_is_sfrm && std::filesystem::is_regular_file(input_file, ec)
                                    && std::filesystem::file_size(input_file, ec) == 0) {
                logger.Error("{} is empty (0 bytes): the file was not written or not copied whole", input_file);
                throw RugnuxInputFailed{EXIT_FAILURE};
            }
            if (input_is_xtc && !all_inputs(JFJochXTCReader::CanRead))
                refuse_mixed();
            if (gain_per_photon && !reader_ptr && !input_is_xtc && !input_is_smv && !input_is_marccd && !input_is_sfrm
                && !input_is_cbf) {
                logger.Error("--gain is for input in detector units (SACLA, CXI, XTC, SMV, marCCD, SFRM, a CCD imgCIF or "
                             "--crystfel-geometry input); {} is read in the units it states", input_file);
                throw RugnuxInputFailed{EXIT_FAILURE};
            }
            if (reader_ptr) {
                // read above
            } else if (input_is_cbf) {
                cbf_reader.ReadFiles(input_file, force_still);
                cbf_counts_in_adu = cbf_reader.CountsInADU();
                reader_ptr = &cbf_reader;
                logger.Info("Read {} CBF images of the sweep containing {}",
                            cbf_reader.GetNumberOfImages(), input_file);
            } else if (input_is_marccd) {
                marccd_reader.ReadFiles(input_file, force_still);
                reader_ptr = &marccd_reader;
                logger.Info("Read {} marCCD images of the sweep containing {}",
                            marccd_reader.GetNumberOfImages(), input_file);
            } else if (input_is_smv) {
                smv_reader.ReadFiles(input_file, force_still);
                reader_ptr = &smv_reader;
                logger.Info("Read {} SMV images of the sweep containing {}",
                            smv_reader.GetNumberOfImages(), input_file);
            } else if (input_is_sfrm) {
                sfrm_reader.ReadFiles(input_file, force_still);
                reader_ptr = &sfrm_reader;
                logger.Info("Read {} Bruker SFRM images of the sweep containing {}",
                            sfrm_reader.GetNumberOfImages(), input_file);
            } else if (input_is_xtc) {
                xtc_reader.ReadFiles(input_files);
                std::vector<std::string> missing;
                // Without a distance the stills search finds it, which needs the reference cell (-C).
                if (!detector_distance_mm && !fixed_reference_unit_cell)
                    missing.emplace_back("--detector-distance");
                detector_distance_unknown = !detector_distance_mm;
                if (!xtc_reader.HasPixelSize() && !pixel_size_um)
                    missing.emplace_back("--pixel-size");
                if (!xtc_reader.HasWavelength() && !wavelength_A)
                    missing.emplace_back("--wavelength");
                if (!missing.empty()) {
                    std::string options;
                    for (const auto &m: missing)
                        options += (options.empty() ? "" : ", ") + m;
                    logger.Error("The XTC does not state the detector distance{}{}: give {} (the beam centre is "
                                 "measured; with -C the distance is too)", xtc_reader.HasPixelSize() ? "" : ", the pixel size",
                                 xtc_reader.HasWavelength() ? "" : ", the wavelength", options);
                    throw RugnuxInputFailed{EXIT_FAILURE};
                }
                reader_ptr = &xtc_reader;
                logger.Info("Read {} XTC still images from {} streams", xtc_reader.GetNumberOfImages(),
                            input_files.size());
            } else {
                // HDF5 is the reader of last resort, so whatever no other reader took ends here - a
                // bzip2-compressed CBF among them - and fails as an HDF5 error. The format's signature
                // sits at byte 0 or at 512 times a power of two.
                bool is_hdf5 = !std::filesystem::is_regular_file(input_file);
                if (std::ifstream in(input_file, std::ios::binary); in && !is_hdf5) {
                    const auto size = std::filesystem::file_size(input_file);
                    for (uint64_t at = 0; at + 8 <= size && !is_hdf5; at = at ? 2 * at : 512) {
                        char sig[8] = {};
                        in.seekg(static_cast<std::streamoff>(at));
                        in.read(sig, 8);
                        is_hdf5 = std::memcmp(sig, "\x89HDF\r\n\x1a\n", 8) == 0;
                    }
                }
                if (!is_hdf5) {
                    logger.Error("{} is in no format rugnux reads (HDF5/NeXus, CBF or .cbf.gz, SMV, marCCD, "
                                 "Bruker SFRM, XTC)", input_file);
                    throw RugnuxInputFailed{EXIT_FAILURE};
                }
                hdf5_reader.ReadFile(input_file);
                reader_ptr = &hdf5_reader;
            }
        }
    } catch (const std::exception &e) {
        logger.Error("Error reading input file: {}", e.what());
        throw RugnuxInputFailed{EXIT_FAILURE};
    }
    JFJochReader &reader = *reader_ptr;
    // --oscillation / --rotation-axis, in place of the file's step and axis before anything reads them. Not in
    // --mode scale, whose reflections were integrated at the goniometer of the run that wrote them.
    std::optional<float> file_oscillation_deg;   // the file's own step, where --oscillation gave another
    if ((oscillation_deg || rotation_axis) && mode != RugnuxMode::Scale) {
        if (input_is_panel_table || input_is_cxi || input_is_crystfel || input_is_xtc) {
            logger.Error("--oscillation and --rotation-axis describe a rotation sweep; {} is a serial stills format",
                         input_file);
            throw RugnuxInputFailed{EXIT_FAILURE};
        }
        const auto file = reader.GetDataset()->experiment.GetGoniometer();
        if (file && file->IsScanning() && oscillation_deg
            && std::fabs(file->GetIncrement_deg()) != std::fabs(*oscillation_deg))
            file_oscillation_deg = std::fabs(file->GetIncrement_deg());
        try {
            reader.SetGoniometer(RugnuxUserGoniometer(file, oscillation_deg, rotation_axis));
        } catch (const std::invalid_argument &e) {
            logger.Error("{}", e.what());
            throw RugnuxInputFailed{EXIT_FAILURE};
        }
        const auto describe = [](const GoniometerAxis &g) {
            const Coord a = g.GetAxis();
            return fmt::format("{:.4f} deg per image about {:.4f},{:.4f},{:.4f}", g.GetIncrement_deg(), a.x + 0.0f,
                               a.y + 0.0f, a.z + 0.0f);
        };
        const GoniometerAxis used = *reader.GetDataset()->experiment.GetGoniometer();
        logger.Info("Goniometer from the command line: {} from {:.3f} deg; the file states {}", describe(used),
                    used.GetStart_deg(), file ? describe(*file) : std::string("none"));
    }

    // The gain of an input in detector units, which states none (SMV, marCCD, XTC and the XFEL formats):
    // --gain, else measured on a few frames spread over the run. Two kinds of detector, told apart by
    // their background:
    // - one whose pixel values resolve single photons (a JUNGFRAU file in keV, an AGIPD file in ADU)
    //   counts photons: its frames are read as whole photons, the spacing of the photon peaks to one, as
    //   a photon-counting detector hands them out. The rounding is the detector's own discrimination - it
    //   takes the sub-photon noise of the empty pixels out - and analysing such frames in their stored
    //   units instead, at the gain, cost a photon-counting still set 0.008 R-free (fewer spots found, a
    //   noisier beam-centre trial).
    // - one whose photons are not resolved (a CCD, an MPCCD, a Rayonix) is analysed in the units it
    //   stores, and the gain - its background's variance per unit mean - enters only where a photon count
    //   is assumed: the spot finder's threshold, the spot-width and defective-pixel tests and the
    //   integration's variances, clip and floors, whose results come out in photons
    //   (BraggIntegrationSettings::pixel_gain). A gain at or below one detector unit per photon (a CCD
    //   read out binned, whose pixels scatter less than their mean through the point spread) is taken as one.
    // A baseline the photon peaks sit on is left in: taken off, the spot finder's threshold falls with the
    // background and picks up noise. Float frames are measured at a sixteenth of their unit, as they
    // would otherwise be rounded to whole units first: a photon of a few keV in a file in keV is a peak
    // only a few units wide; analysed in their own units, they are rounded to whole ones.
    // --gain replaces the value measured, not the kind of detector, which its background still says.
    std::optional<float> detector_gain;
    const bool counts_in_adu = input_is_smv || input_is_marccd || input_is_sfrm || input_is_xtc || input_is_panel_table
                               || input_is_cxi || input_is_crystfel || (input_is_cbf && cbf_counts_in_adu);
    const bool xfel_input = input_is_panel_table || input_is_cxi || input_is_crystfel;
    // A CBF is in detector units only where it is a full imgCIF that names a CCD (CountsInADU).
    if (gain_per_photon && input_is_cbf && !counts_in_adu) {
        logger.Error("--gain is for input in detector units; {} is a CBF of counted photons", input_file);
        exit(EXIT_FAILURE);
    }
    std::vector<uint32_t> inactive_pixels;   // masked as dead below (RugnuxMeasuredGain::constant)
    if (counts_in_adu) {
        const bool float_frames = xfel_input && xfel_reader.StoredFloat();
        const float unit = float_frames ? 1.0f / 16.0f : 1.0f;
        if (float_frames)
            xfel_reader.ApplyGain(unit);
        const RugnuxMeasuredGain g = RugnuxMeasureGain(reader, nthreads);
        if (float_frames)
            xfel_reader.ClearGain();
        if (g.peaks) {
            const float peak_gain = gain_per_photon.value_or(g.peaks->gain * unit);
            logger.Info("Gain: {:.3f} detector units per photon, {}{}", peak_gain,
                        gain_per_photon ? "as given; the background shows photon peaks"
                                        : "the spacing of the photon peaks of the background",
                        g.peaks->pedestal != 0.0f
                                ? fmt::format(", its zero-photon peak on a baseline of {:.1f}, left in", g.peaks->pedestal * unit)
                                : std::string());
            if (xfel_input) {
                xfel_reader.ApplyGain(peak_gain);
                logger.Info("Gain: the detector resolves single photons, so its frames are counted in whole photons as read");
            } else
                detector_gain = peak_gain;
        } else if (gain_per_photon || g.variance) {
            detector_gain = gain_per_photon ? *gain_per_photon : *g.variance;
            logger.Info("Gain: {:.3f} detector units per photon, {}", *detector_gain,
                        gain_per_photon ? "as given" : "the variance per unit mean of the background");
        } else
            logger.Info("Gain: the input states none and its background does not show it; its counts are taken as photons");
        // Outside the active area (RugnuxMeasuredGain::constant).
        if (g.constant_pixels > 0) {
            inactive_pixels = g.constant;
            logger.Info("Inactive pixels: {} masked, holding one value on all {} frames of the gain measurement",
                        g.constant_pixels, background_gain::GAIN_MAX_FRAMES);
        }
    } else if (const auto input_dataset = reader.GetDataset()) {
        // A JUNGFRAU file states the energy of one count; where that is not the particle's own, a particle
        // leaves several counts.
        const DiffractionExperiment &x = input_dataset->experiment;
        if (const float gain = RugnuxJungfrauGain(x); gain != 1.0f) {
            detector_gain = gain;
            logger.Info("Gain: {:.1f} counts per {}, a {:.1f} keV beam at the {:.3f} keV per count the file states",
                        gain, x.IsElectronSource() ? "electron" : "photon", x.GetIncidentEnergy_keV(),
                        x.GetPhotonEnergyForConversion_keV());
        }
    }
    // --mask, --mask-add: a TIFF in the layout the frames are stored in (the _detector.tiff of a run is
    // one), its non-zero pixels masked. Here, after the gain measurement, which places an XFEL input anew
    // and its mask with it; the inactive pixels are measured and not drawn, so they go in after.
    // --mask is the whole mask: it stands in for the input's mask and for the beam-stop shadow alike,
    // so no shadow is looked for on top of it.
    if (!mask_file.empty())
        mask_beam_stop = false;
    for (const bool replace: {true, false}) {
        const std::string &file = replace ? mask_file : mask_add_file;
        if (file.empty())
            continue;
        try {
            std::ifstream f(file, std::ios::binary);
            if (!f)
                throw std::runtime_error("cannot open the file");
            const std::string bytes((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
            std::vector<uint8_t> buffer;
            const CompressedImage image = ReadTIFF(bytes, buffer);
            const auto before = reader.GetDataset();
            PixelMask mask = *before->pixel_mask;
            if (replace)
                mask.ReplaceMask(before->experiment, image);
            else
                mask.AddUserMask(before->experiment, image);
            reader.SetPixelMask(mask);
            const auto masked = [](const PixelMask &m) {
                return std::count_if(m.GetMask().begin(), m.GetMask().end(), [](uint32_t v) { return v != 0; });
            };
            logger.Info("{} {}: {} pixels masked, {} in the input", replace ? "--mask" : "--mask-add", file,
                        masked(mask), masked(*before->pixel_mask));
        } catch (const std::exception &e) {
            logger.Error("{} {}: {}", replace ? "--mask" : "--mask-add", file, e.what());
            throw RugnuxInputFailed{EXIT_FAILURE};
        }
    }
    if (!inactive_pixels.empty())
        reader.AddDeadPixelMask(inactive_pixels);
    const float adu_per_photon = std::max(1.0f, detector_gain.value_or(1.0f));   // as ApplyRugnuxPixelGain takes it
    if (counts_in_adu && !(xfel_input && xfel_reader.CountsInPhotons()))
        logger.Info("Gain: the frames are analysed in their own units{}", adu_per_photon > 1.0f
                    ? fmt::format(", {:.3f} of them to a photon; intensities and sigmas in photons", adu_per_photon)
                    : std::string(", one to a photon"));

    dataset = reader.GetDataset();
    if (!dataset) {
        logger.Error("No experiment dataset found in the input file");
        throw RugnuxInputFailed{EXIT_FAILURE};
    }

    if (rotation_indexing_image_count <= 0) {
        logger.Error("Invalid number of rotation indexing images: {}", rotation_indexing_image_count);
        throw RugnuxInputFailed{EXIT_FAILURE};
    }

    // --cell-from-file: the cell and space group stored in the input file, taken as if typed with -C
    // and -S. A -C or -S on the command line wins over the file.
    if (cell_from_file) {
        const auto file_cell = dataset->experiment.GetUnitCell();
        const auto &file_space_group = dataset->experiment.GetGemmiSpaceGroup();
        if (space_group == nullptr && file_space_group) {
            space_group = gemmi::find_spacegroup_by_name(file_space_group->xhm());
            logger.Info("--cell-from-file: space group {} (number {}) taken from the input file",
                        space_group->xhm(), space_group->number);
        } else if (!file_space_group)
            logger.Info("--cell-from-file: the input file stores no space group");
        if (!fixed_reference_unit_cell && file_cell) {
            fixed_reference_unit_cell = file_cell;
            unit_cell_typed = true;
            logger.Info("--cell-from-file: unit cell {:.3f} {:.3f} {:.3f} {:.2f} {:.2f} {:.2f} taken from the input file",
                        file_cell->a, file_cell->b, file_cell->c, file_cell->alpha, file_cell->beta, file_cell->gamma);
        } else if (!file_cell)
            logger.Info("--cell-from-file: the input file stores no unit cell");
        // The same check as for -S with -C, now that the file's values are in.
        if (space_group != nullptr && fixed_reference_unit_cell) {
            const IndexingSettings defaults;
            const std::string mismatch = CellGroupMismatch(*fixed_reference_unit_cell, *space_group,
                                                           defaults.GetUnitCellDistTolerance(),
                                                           defaults.GetUnitCellAngleTolerance_deg());
            if (!mismatch.empty()) {
                logger.Error("--cell-from-file: the cell and the space group do not fit together: space group {}. "
                             "Correct the cell or the space group with -C or -S", mismatch);
                throw RugnuxInputFailed{EXIT_FAILURE};
            }
        }
    }

    // A cell given with -C and no -S is read literally: an angle is 90 or 120 deg only where it was
    // typed so, and the angles as typed fix the crystal system - the lattice is then indexed in it,
    // never above or below, and only the space group within it is searched. Three 90s: orthorhombic,
    // or tetragonal / cubic where the lengths are equal within the usual tolerance; two 90s and a
    // 120: hexagonal; two 90s: monoclinic; three equal angles: rhombohedral; anything else names a
    // triclinic lattice, whose group is P 1 - and the run then goes as with -S P1. Only a cell typed by
    // the user: a measured cell a joint run hands a sweep to process again has no literal angles.
    if (fixed_reference_unit_cell && unit_cell_typed && space_group == nullptr) {
        const auto &c = *fixed_reference_unit_cell;
        const int n90 = (c.alpha == 90.0f) + (c.beta == 90.0f) + (c.gamma == 90.0f);
        const bool has120 = c.alpha == 120.0f || c.beta == 120.0f || c.gamma == 120.0f;
        if (n90 == 3) {
            const auto s = LatticeSearch(CrystalLattice(c)).system;
            fixed_lattice_system = (s == gemmi::CrystalSystem::Tetragonal || s == gemmi::CrystalSystem::Cubic)
                                   ? s : gemmi::CrystalSystem::Orthorhombic;
        } else if (n90 == 2)
            fixed_lattice_system = has120 ? gemmi::CrystalSystem::Hexagonal : gemmi::CrystalSystem::Monoclinic;
        else if (c.alpha == c.beta && c.beta == c.gamma)
            fixed_lattice_system = gemmi::CrystalSystem::Trigonal;
        if (fixed_lattice_system)
            logger.Info("The cell given with -C fixes the crystal system: {}",
                        gemmi::crystal_system_str(*fixed_lattice_system));
        else {
            space_group = gemmi::find_spacegroup_by_number(1);
            logger.Info("The cell given with -C has no angles that make it more than triclinic: space group P 1");
        }
    }
    if (space_group != nullptr)
        logger.Info("Using space group {} (number {})", space_group->hm, space_group->number);

    logger.Info("Loaded dataset from {}", input_file);
    // --mode scale on one rotation sweep goes on from its integrated frames as --mode mx did (RunIntegrated): from
    // here on it is set up as --mode mx, but for the frames and the wavelength they were integrated at.
    const bool scale_rotation = mode == RugnuxMode::Scale && input_files.size() == 1
                                && RugnuxRotationData(dataset->experiment) && !force_still;
    // Recorded in the reflection files.
    output_provenance.command_line = provenance.command_line;
    DescribeInput(input_file, output_provenance);
    output_provenance.collection_date = dataset->arm_date;
    output_provenance.jfjoch_release = dataset->jfjoch_release;
    {
        // The header as the file states it, before anything is measured: what a question about a run
        // is answered from first. The wavelength is the one used: --wavelength, where given, is not
        // refined later, so the file's value would be printed for a run that never used it (--mode scale
        // keeps the wavelength its reflections were integrated at).
        const auto &x = dataset->experiment;
        const auto gonio = x.GetGoniometer();
        const auto [direct_x, direct_y] = x.GetDiffractionGeometry().GetDirectBeam_pxl();
        const bool wavelength_given = wavelength_A && mode != RugnuxMode::Scale;
        const float used_wavelength_A = wavelength_given ? *wavelength_A : x.GetWavelength_A();
        const std::string wavelength_source =
                wavelength_given ? fmt::format(" (--wavelength; the file states {:.5f} A)", x.GetWavelength_A()) : "";
        logger.Info("Header: {} images, detector {} {} x {} px of {:.4f} mm, wavelength {:.5f} A{}, distance "
                    "{:.3f} mm, beam {:.2f} {:.2f} px (direct beam {:.2f} {:.2f}), tilt {:.4f} {:.4f} deg, {}, "
                    "polarization {}",
                    reader.GetNumberOfImages(), x.GetDetectorDescription(), x.GetXPixelsNum(), x.GetYPixelsNum(),
                    x.GetPixelSize_mm(), used_wavelength_A, wavelength_source, x.GetDetectorDistance_mm(),
                    x.GetBeamX_pxl(),
                    x.GetBeamY_pxl(), direct_x, direct_y, x.GetPoniRot1_rad() * 180.0 / PI,
                    x.GetPoniRot2_rad() * 180.0 / PI,
                    gonio ? fmt::format("rotation from {:.3f} deg by {:.4f} deg per image", gonio->GetStart_deg(),
                                        gonio->GetIncrement_deg())
                          : std::string("no rotation axis"),
                    x.GetPolarizationFactor() ? fmt::format("{:.3f}", *x.GetPolarizationFactor())
                                              : std::string("not stated"));
        console->OnNote(fmt::format("{} images, {} {} x {} px", reader.GetNumberOfImages(),
                                    x.GetDetectorDescription(), x.GetXPixelsNum(), x.GetYPixelsNum()));
        console->OnNote(fmt::format("{:.4f} A, {:.1f} mm, {}", used_wavelength_A, x.GetDetectorDistance_mm(),
                                    gonio ? fmt::format("{:.3f} deg per image", gonio->GetIncrement_deg())
                                          : std::string("no rotation axis")));
    }

    std::vector<MergedReflection> reference_data;
    bool reference_has_free_flags = false;
    const gemmi::SpaceGroup *reference_space_group = nullptr;
    std::optional<UnitCell> reference_cell;
    if (!ref_mtz.empty()) {
        try {
            const auto reference = LoadReferenceMtz(
                ref_mtz, ref_column.empty() ? std::nullopt : std::optional<std::string>(ref_column));
            reference_data = reference.reflections;
            reference_has_free_flags = reference.has_free_flags;

            logger.Info("Loaded {} reference reflections from {} ({}, column {}{}{})",
                        reference_data.size(), ref_mtz, reference.source, reference.used_column,
                        reference.squared ? ", squared to intensity" : "",
                        reference.default_column ? ", auto-selected" : ", user-specified");
            if (reference.has_free_flags)
                logger.Info("Reference carries R-free flags (column {}): {} of {} free; the merged "
                            "reflections will inherit this test set",
                            reference.free_column, reference.n_free, reference_data.size());
            if (reference.d_max > 0.0)
                logger.Info("Reference resolution range {:.2f} - {:.2f} A", reference.d_max, reference.d_min);
            if (reference.cell.has_value())
                logger.Info("Reference unit cell: a={:.3f} b={:.3f} c={:.3f} alpha={:.2f} beta={:.2f} gamma={:.2f}",
                            reference.cell->a, reference.cell->b, reference.cell->c,
                            reference.cell->alpha, reference.cell->beta, reference.cell->gamma);
            if (!reference.space_group_name.empty())
                logger.Info("Reference space group: {} (number {})",
                            reference.space_group_name, reference.space_group_number.value_or(0));

            // Check the reference against the cell that will actually drive the merge. --scale merges
            // in the cell stored in the input file (as the former jfjoch_scale did); the -C override
            // only takes effect on the full-analysis path, which otherwise determines its cell later by
            // indexing (unknown here, so nothing can be checked yet).
            const std::optional<UnitCell> data_cell =
                mode == RugnuxMode::Scale ? dataset->experiment.GetUnitCell() : fixed_reference_unit_cell;
            const auto warning = ReferenceConsistencyWarning(
                reference, data_cell,
                space_group != nullptr ? std::optional<int>(space_group->number) : std::nullopt);
            if (!warning.empty())
                logger.Warning("{}", warning);

            // A reference MTZ fixes the space group and unit cell, unless -S / -C override them.
            // (-S with the wrong enantiomorph, or -C with a different cell, is allowed - the explicit
            // flag always wins.) The cell is a soft reference: indexing may drift within tolerance.
            // The group in the setting the reference is written in, not only its number: its
            // intensities and free-R flags are indexed on those axes.
            if (!reference.space_group_xhm.empty())
                reference_space_group = gemmi::find_spacegroup_by_name(reference.space_group_xhm);
            reference_cell = reference.cell;
            // --mode scale on stills re-merges reflections already indexed on the file's axes and cannot
            // move them, so there the reference names only the group; the full pipeline (and --mode scale
            // on a rotation sweep) puts the merge into the reference's frame and takes its setting as well.
            if (space_group == nullptr && reference_space_group != nullptr) {
                space_group = mode == RugnuxMode::Scale && !scale_rotation
                                  ? gemmi::find_spacegroup_by_number(reference_space_group->number)
                                  : reference_space_group;
                logger.Info("Fixing space group from reference MTZ: {} ({})",
                            reference_space_group->xhm(), reference_space_group->number);
            }
            if (!fixed_reference_unit_cell.has_value() && reference.cell.has_value()) {
                fixed_reference_unit_cell = reference.cell;
                logger.Info("Fixing reference unit cell from reference MTZ (indexing may drift within tolerance)");
            }
        } catch (const std::exception &e) {
            logger.Error("Error reading reference {}: {}", ref_mtz, e.what());
            throw RugnuxInputFailed{EXIT_FAILURE};
        }
    }

    // --free-flags: only the test set. Read here like a reference, but none of the rest of it is used.
    std::vector<MergedReflection> free_flags_data;
    if (!free_flags_file.empty()) {
        try {
            const auto flags = LoadReferenceMtz(free_flags_file, std::nullopt);
            if (!flags.has_free_flags) {
                logger.Error("{} carries no R-free flags (no FreeR_flag-like column, no _refln.status)", free_flags_file);
                throw RugnuxInputFailed{EXIT_FAILURE};
            }
            free_flags_data = flags.reflections;
            logger.Info("R-free flags from {} (column {}): {} of {} free, taken by the merge where these data match "
                        "it on the model's axes", free_flags_file, flags.free_column, flags.n_free,
                        flags.reflections.size());
        } catch (const std::exception &e) {
            logger.Error("Error reading {}: {}", free_flags_file, e.what());
            throw RugnuxInputFailed{EXIT_FAILURE};
        }
    }

    // --mode scale: re-scale and merge the already-integrated reflections stored in the input file,
    // without re-running spot finding or integration (folded in from the former rugnux_scale tool).
    if (mode == RugnuxMode::Scale) {
        // Re-scaling reads reflections a previous run integrated, which only a _process.h5 holds.
        if (input_is_cbf || input_is_marccd || input_is_smv || input_is_sfrm || input_is_crystfel || input_is_panel_table || input_is_cxi
            || input_is_xtc) {
            logger.Error("--mode scale needs the integrated reflections in a _process.h5; "
                         "a raw image sweep holds none. Run --mode mx on it first.");
            throw RugnuxInputFailed{EXIT_FAILURE};
        }
        // Every frame of each _process.h5 is re-merged; the frames are chosen with a split description.
        if (start_image != 0 || end_image >= 0 || image_stride != 1) {
            logger.Error("-s/-e/-t cannot be used with --mode scale: it re-merges every frame of the _process.h5 "
                         "file(s); choose frames with a split description (.json) instead");
            throw RugnuxInputFailed{EXIT_FAILURE};
        }
        // A rotation sweep: the run goes on from the frames as the image pass of the run that wrote the file left
        // them, exactly as that run went on (Rugnux::RunIntegrated) - the merge, the space-group search, the
        // rocking width and everything after them are --mode mx's.
        if (scale_rotation) {
            IntegratedRequest request;
            // A file written before the lattice its frames were integrated on was recorded: its frames in the
            // setting of its cell and group, which stand in for the lattice's class.
            const bool as_written = dataset->integration_lattice.has_value();
            request.outcomes = hdf5_reader.ReadReflections(0, {}, false, nullptr, as_written);
            if (as_written) {
                request.lattice = *dataset->integration_lattice;
                request.lattice_type = *dataset->integration_lattice_type;
            } else {
                const gemmi::SpaceGroup sg = dataset->experiment.GetSpaceGroupOrP1();
                if (!dataset->experiment.GetUnitCell()) {
                    logger.Error("{} states no unit cell its reflections were integrated in", input_file);
                    throw RugnuxInputFailed{EXIT_FAILURE};
                }
                request.lattice = dataset->rotation_lattice.value_or(CrystalLattice(*dataset->experiment.GetUnitCell()));
                request.lattice_type = LatticeMessage{.centering = sg.centring_type(), .niggli_class = 0,
                                                      .crystal_system = sg.crystal_system()};
            }
            // The ice its run measured on the images, pooled as that run pooled it (JFJochReceiverPlots)
            SweepIce ice;
            for (const float v : dataset->ice_ring_score)
                if (std::isfinite(v)) {
                    ice.score_sum += v;
                    ++ice.score_frames;
                }
            for (const float v : dataset->spot_count_ice_rings)
                if (std::isfinite(v)) ice.ring_spots += v;
            for (const float v : dataset->spot_count_ice_control)
                if (std::isfinite(v)) ice.control_spots += v;
            request.ice = {ice};
            const int64_t integrated = std::ranges::count_if(request.outcomes,
                                                             [](const IntegrationOutcome &o) { return !o.Empty(); });
            logger.Info("Read the reflections of {} frames, {} of them integrated on a {}-centred {} lattice",
                        request.outcomes.size(), integrated, request.lattice_type.centering,
                        gemmi::crystal_system_str(request.lattice_type.crystal_system));
            integrated_request = std::move(request);
            // What the run that wrote the file counted on its images, which this one has none of
            integrated_finish = [this, integrated](ProcessResult &result) {
                const auto &indexed = dataset->indexing_result;
                result.images_integrated = integrated;
                result.spot_resolution_estimate_A = SpotResolutionEstimate(dataset->resolution_estimate);
                if (indexed.size() == result.images_processed) {
                    result.images_indexed = std::ranges::count_if(indexed, [](float v) { return v > 0.0f; });
                    result.indexing_rate = static_cast<float>(*result.images_indexed)
                                           / static_cast<float>(std::max<uint64_t>(1, result.images_processed));
                    if (result.outputs && result.outputs->plot)
                        result.outputs->plot->indexed = indexed;
                }
                // The images' own analysis, as that run measured it
                if (result.outputs && result.outputs->plot) {
                    result.outputs->plot->bkg_estimate = dataset->bkg_estimate;
                    result.outputs->plot->resolution_A = dataset->resolution_estimate;
                    result.outputs->plot->spot_count = dataset->spot_count;
                }
            };
        }
    }
    if (mode == RugnuxMode::Scale && !integrated_request) {
        // --mode scale re-merges the reflections of stills that are already integrated and already indexed; it
        // runs no space-group search and makes no P1 merge, so there is no ledger to print here. Said out loud
        // because silence would read as "the ledger found nothing".
        if (finalist_ledger_flag)
            logger.Warning("No finalist ledger: --mode scale re-merges an already-determined group and "
                           "runs no space-group search. Use --mode mx, which makes the P1 merge the "
                           "ledger is folded from.");
        // Several files: the stills of several runs merged as one, in the order given, each frame with the
        // geometry of its own file. The cell, the group, the given cell and the rocking curve merged in are
        // the first file's, unless -C / -S give them; the ice gate pools every file's frames.
        std::vector<float> ice_ring_score = dataset->ice_ring_score;
        std::vector<float> spot_count_ice_rings = dataset->spot_count_ice_rings;
        std::vector<float> spot_count_ice_control = dataset->spot_count_ice_control;
        std::vector<std::unique_ptr<JFJochHDF5Reader>> more;   // the files after the first
        if (input_files.size() > 1) {
            const auto describe = [this](const std::string &f, const JFJochReaderDataset &d) {
                const auto sg = d.experiment.GetGemmiSpaceGroup();
                return ScaleInput{f, d.experiment.GetGoniometer().has_value() && !force_still,
                                  d.experiment.GetUnitCell(),
                                  sg ? std::optional<int>(sg->number) : std::nullopt};
            };
            std::vector<ScaleInput> inputs = {describe(input_file, *dataset)};
            for (size_t k = 1; k < input_files.size(); ++k) {
                auto r = std::make_unique<JFJochHDF5Reader>();
                try {
                    r->ReadFile(input_files[k]);
                } catch (const std::exception &e) {
                    logger.Error("{} cannot be read: {}", input_files[k], e.what());
                    throw RugnuxInputFailed{EXIT_FAILURE};
                }
                if (!r->GetDataset()) {
                    logger.Error("No experiment dataset found in {}", input_files[k]);
                    throw RugnuxInputFailed{EXIT_FAILURE};
                }
                inputs.push_back(describe(input_files[k], *r->GetDataset()));
                more.push_back(std::move(r));
            }
            if (const auto refusal = ScaleInputsRefusal(inputs, fixed_reference_unit_cell.has_value(),
                                                        space_group != nullptr, IndexingSettings());
                !refusal.empty()) {
                logger.Error("{}", refusal);
                throw RugnuxInputFailed{EXIT_FAILURE};
            }
        }
        // A stills merge reads the store the image pass would have kept (StillReflection): the frames' reflections
        // are read straight into it, without the full ones.
        // A stills merge's memory, planned from the files' reflection counts before anything is read
        // (PlanStillsObservations): where it does not fit the host, the observations are read into files beside
        // the output, and the scaling's per-observation arrays are kept there too.
        ReflectionArena stills_arena;
        ObservationSpill stills_spill;
        {
            size_t frames = hdf5_reader.GetNumberOfImages();
            size_t observations = hdf5_reader.ReflectionCount().value_or(0);
            bool counted = hdf5_reader.ReflectionCount().has_value();
            for (const auto &r : more) {
                const auto n = r->ReflectionCount();
                counted = counted && n.has_value();
                observations += n.value_or(0);
                frames += r->GetNumberOfImages();
            }
            if (counted) {
                const size_t budget = HostMemoryBudget();
                const StillsMemoryPlan plan = PlanStillsObservations(frames, observations, 0, budget);
                logger.Info("Memory plan: {} frames, {:.3g} observations - {:.1f} GB to read them, {:.1f} GB more to "
                            "scale them and {:.1f} GB for the frames, of the host budget's {:.1f} GB", frames,
                            static_cast<double>(observations), plan.frames_bytes / 1e9, plan.scaling_bytes / 1e9,
                            plan.per_frame_bytes / 1e9, budget / 1e9);
                if (!plan.warning.empty())
                    logger.Warning("Memory plan: {}", plan.warning);
                if (plan.spill) {
                    const std::string dir = std::filesystem::path(output_prefix).parent_path().string();
                    const std::string spill_dir = dir.empty() ? "." : dir;
                    try {
                        CheckSpillSpace(spill_dir, plan);
                    } catch (const std::exception &e) {
                        logger.Error("{}", e.what());
                        throw RugnuxInputFailed{EXIT_FAILURE};
                    }
                    stills_arena.SpillTo(spill_dir);
                    stills_spill = ObservationSpill{spill_dir, plan.window_bytes};
                    logger.Warning("The observations do not fit the host budget beside their scaling: they are kept in "
                                   "files in {} ({:.1f} GB of disk) and read back as the scaling needs them, which is "
                                   "slower", spill_dir, plan.DiskBytes() / 1e9);
                }
            }
        }
        auto reflections = hdf5_reader.ReadReflections(0, {}, true, &stills_arena);
        // Per frame, whether the run that wrote its file indexed it (imageIndexed); NaN in a file without it.
        std::vector<float> image_indexed;
        bool image_indexed_known = true;
        const auto append_indexed = [&](const JFJochReaderDataset &d, size_t first, size_t n) {
            image_indexed_known = image_indexed_known && d.indexing_result.size() >= first + n;
            for (size_t i = first; i < first + n; ++i)
                image_indexed.push_back(i < d.indexing_result.size() ? d.indexing_result[i] : NAN);
        };
        // Per frame, what the run that wrote its file measured on the image (NaN where the file does not say).
        std::vector<float> bkg_estimate, resolution_estimate, spot_count;
        const auto append_image_analysis = [&](const JFJochReaderDataset &d, size_t n) {
            for (size_t i = 0; i < n; ++i) {
                bkg_estimate.push_back(i < d.bkg_estimate.size() ? d.bkg_estimate[i] : NAN);
                resolution_estimate.push_back(i < d.resolution_estimate.size() ? d.resolution_estimate[i] : NAN);
                spot_count.push_back(i < d.spot_count.size() ? d.spot_count[i] : NAN);
            }
        };
        append_indexed(*dataset, 0, reflections.size());
        append_image_analysis(*dataset, reflections.size());
        std::vector<size_t> input_first_frame = {0};   // of each file, in `reflections`
        {
            size_t frames = reflections.size();
            for (const auto &r : more)
                frames += r->GetNumberOfImages();
            reflections.reserve(frames);   // grown file by file, a run of millions of frames would be copied
        }
        for (const auto &r : more) {
            input_first_frame.push_back(reflections.size());
            AppendScaleInput(reflections, r->ReadReflections(0, {}, true, &stills_arena));
            const auto &d = *r->GetDataset();
            append_indexed(d, 0, reflections.size() - input_first_frame.back());
            append_image_analysis(d, reflections.size() - input_first_frame.back());
            ice_ring_score.insert(ice_ring_score.end(), d.ice_ring_score.begin(), d.ice_ring_score.end());
            spot_count_ice_rings.insert(spot_count_ice_rings.end(), d.spot_count_ice_rings.begin(),
                                        d.spot_count_ice_rings.end());
            spot_count_ice_control.insert(spot_count_ice_control.end(), d.spot_count_ice_control.begin(),
                                          d.spot_count_ice_control.end());
        }
        input_first_frame.push_back(reflections.size());
        ReturnFreeHeap();   // the reading's own buffers, before the merge
        if (split) {
            std::vector<const JFJochReaderDataset *> datasets = {dataset.get()};
            for (const auto &r : more)
                datasets.push_back(r->GetDataset().get());
            AssignSplitGroups(std::vector<int64_t>(input_first_frame.begin(), input_first_frame.end() - 1),
                              static_cast<int64_t>(reflections.size()), datasets);
        }
        std::vector<ScaleInputCount> input_counts;
        if (input_files.size() > 1)
            for (size_t k = 0; k < input_files.size(); ++k) {
                ScaleInputCount c{input_files[k], static_cast<int64_t>(input_first_frame[k + 1] - input_first_frame[k])};
                for (size_t i = input_first_frame[k]; i < input_first_frame[k + 1]; ++i)
                    c.indexed += !reflections[i].Empty();
                logger.Info("Input {}: {} images, {} indexed, from {}", k + 1, c.images, c.indexed, c.file);
                input_counts.push_back(c);
            }

        DiffractionExperiment experiment(dataset->experiment);
        configure_offline_output(experiment, output_prefix);
        // The reflections in the file are already indexed, so the cell and space group they were
        // integrated in are the file's to supply here - but an explicit -S / -C still wins.
        if (space_group != nullptr)
            experiment.SetSpaceGroup(*space_group);
        if (fixed_reference_unit_cell.has_value())
            experiment.SetUnitCell(fixed_reference_unit_cell);
        // ...on the metric that group fixes, as the full pipeline writes it: a file from before it did,
        // or a -S the stored cell was not refined under, can hold a cell the group cannot describe.
        if (experiment.GetUnitCell() && experiment.GetGemmiSpaceGroup())
            if (const auto constrained = CellConstrainedToGroup(*experiment.GetUnitCell(),
                                                                *experiment.GetGemmiSpaceGroup())) {
                logger.Info("Cell constrained to {}: a={:.4f} b={:.4f} c={:.4f} alpha={:.3f} beta={:.3f} "
                            "gamma={:.3f}", experiment.GetGemmiSpaceGroup()->xhm(), constrained->a,
                            constrained->b, constrained->c, constrained->alpha, constrained->beta,
                            constrained->gamma);
                experiment.SetUnitCell(constrained);
            }
        // Stills: a rotation sweep is run from its integrated frames as --mode mx (scale_rotation, above).
        IndexingSettings indexing_settings;
        indexing_settings.RotationIndexing(false);
        // Without the axis under --force-still, as in --mode mx: the unmerged export would otherwise read
        // the frames as a sweep.
        if (force_still)
            experiment.Goniometer(std::nullopt);

        // --detect-ice-rings, applied here as well as on the full path below: this block returns
        // before that one runs, so without it the flag is silently ignored by --scale. Same
        // precedence as there - command line, then the file, then the geometry's default.
        if (detect_ice_rings.has_value())
            experiment.DetectIceRings(detect_ice_rings.value());
        else if (!dataset->file_detect_ice_rings.has_value())
            experiment.DetectIceRings(indexing_settings.GetRotationIndexing());
        experiment.ImportIndexingSettings(indexing_settings);

        // Start from the same defaults the full pipeline uses, so --scale reproduces the merge that wrote
        // the _process.h5 rather than a weaker model of its own. Every CLI override below then applies on
        // top, exactly as in the full-analysis path.
        ScalingSettings scaling_settings = RugnuxDefaultScalingSettings(false);
        if (d_min_scale_merge)
            scaling_settings.HighResolutionLimit_A(d_min_scale_merge.value());
        if (d_max_scale_merge)
            scaling_settings.LowResolutionLimit_A(*d_max_scale_merge > 0.0f
                                                  ? std::optional<double>(*d_max_scale_merge) : std::nullopt);
        if (resolution_cutoff_method) scaling_settings.ResolutionCutoff(*resolution_cutoff_method);
        if (resolution_cc_target) scaling_settings.ResolutionCCTarget(*resolution_cc_target);
        if (report_shell_count) scaling_settings.ReportShellCount(*report_shell_count);
        if (report_resolution_arg)
            scaling_settings.ReportResolutionRange_A(
                ParseReportResolution(*report_resolution_arg, scaling_settings, logger));
        scaling_settings.MergeFriedel(!anomalous_mode);
        scaling_settings.MinPartiality(min_partiality_arg.value_or(scaling_settings.GetMinPartiality()));
        scaling_settings.MinCapturedFraction(
            min_captured_fraction_arg.value_or(scaling_settings.GetMinCapturedFraction()));
        scaling_settings.CaptureUncertaintyCoeff(
            capture_uncertainty_arg.value_or(scaling_settings.GetCaptureUncertaintyCoeff()));
        scaling_settings.ForcedMosaicity(forced_mosaicity_arg);
        scaling_settings.MinCCForImage(min_image_cc / 100.0);   // --min-image-cc is percent; the setting is a fraction
        scaling_settings.StillsPartialityRefine(!simple_stills_flag);
        scaling_settings.ExpectedVarianceMerge(!no_expected_variance_merge);
        if (ice_min_score_arg)
            scaling_settings.IceMinScore(static_cast<float>(*ice_min_score_arg));
        if (ice_min_spot_ratio_arg)
            scaling_settings.IceMinSpotRatio(static_cast<float>(*ice_min_spot_ratio_arg));
        scaling_settings.OutlierRejectNsigma(
            outlier_reject_nsigma.value_or(scaling_settings.GetOutlierRejectNsigma()));
        scaling_settings.ScaleFulls(scale_fulls_arg.value_or(scaling_settings.GetScaleFulls()));
        scaling_settings.SmoothGDegrees(smooth_g_deg_arg.value_or(scaling_settings.GetSmoothGDegrees()));
        scaling_settings.RelativeBDegrees(relative_b_deg_arg.value_or(0.0));   // opt-in only; default off
        if (no_scaling_corrections)
            scaling_settings.CorrectionSurfaces(false);
        experiment.ImportScalingSettings(scaling_settings);

        if (!experiment.GetUnitCell()) {
            logger.Error("Experiment unit cell not found, cannot update reflection resolution");
            throw RugnuxInputFailed{EXIT_FAILURE};
        }
        // The stored reflections have to be in the setting of the cell they are about to be merged in,
        // or the merge's per-frame cell gate rejects every observation and the run dies far downstream
        // complaining about resolution shells. The reader has already applied /entry/MX/reindexMatrix,
        // so a file that carries one arrives consistent; one written before that dataset existed, by a
        // run whose space-group search re-seated the lattice after the images had gone to file, does
        // not - and the change of basis cannot be recovered from it, because the stored lattices carry
        // each frame's own goniometer rotation. Say so here, where both cells can be named, instead of
        // merging indices in a frame they do not belong to.
        {
            const UnitCell merge_cell = experiment.GetUnitCell().value();
            const float dist_tol = experiment.GetIndexingSettings().GetUnitCellDistTolerance();
            const float ang_tol = experiment.GetIndexingSettings().GetUnitCellAngleTolerance_deg();
            size_t n_indexed = 0, n_agree = 0;
            std::optional<UnitCell> file_cell;
            for (const auto &o : reflections)
                if (!o.Empty()) {
                    ++n_indexed;
                    const auto cell = o.latt.GetUnitCell();
                    if (cell.is_close(merge_cell, dist_tol, ang_tol))
                        ++n_agree;
                    else if (!file_cell)
                        file_cell = cell;
                }
            if (n_indexed > 0 && n_agree == 0) {
                logger.Error("The per-image lattices stored in this file are not in the setting of the "
                             "cell it is being merged in, so no observation can be used. Merging in "
                             "a={:.3f} b={:.3f} c={:.3f} alpha={:.2f} beta={:.2f} gamma={:.2f}, but all "
                             "{} indexed images are in a={:.3f} b={:.3f} c={:.3f} alpha={:.2f} "
                             "beta={:.2f} gamma={:.2f}{}. Merge in the setting the file is in with "
                             "-S 1 -C {:.4f},{:.4f},{:.4f},{:.4f},{:.4f},{:.4f}, or reprocess the "
                             "images with --mode mx.",
                             merge_cell.a, merge_cell.b, merge_cell.c, merge_cell.alpha,
                             merge_cell.beta, merge_cell.gamma, n_indexed,
                             file_cell->a, file_cell->b, file_cell->c, file_cell->alpha,
                             file_cell->beta, file_cell->gamma,
                             dataset->reindex_matrix
                                 ? "" : " (the file carries no /entry/MX/reindexMatrix, so it was "
                                        "written before that was recorded)",
                             file_cell->a, file_cell->b, file_cell->c, file_cell->alpha,
                             file_cell->beta, file_cell->gamma);
                throw RugnuxInputFailed{EXIT_FAILURE};
            }
        }

        // The cell has to carry the group's own symmetry axes, not merely its centring. --mode scale
        // takes both from the file unless -S / -C override them, and an override that puts a 4-fold on
        // an axis the crystal does not have merges the data through operators that do not act on its
        // indices: measured, -S P41212 on a run indexed a=37.909 b=78.031 c=77.594 reported
        // COMPLETENESS= 195.3, since the possible-reflection count is then computed in one frame and
        // the observations in another. Nothing downstream can notice, so the check belongs here, with
        // both the cell and the group in hand.
        if (const auto merge_sg = experiment.GetGemmiSpaceGroup()) {
            const UnitCell uc = experiment.GetUnitCell().value();
            const double violation = MetricViolation(uc, *merge_sg);
            if (violation > MAX_METRIC_VIOLATION) {
                logger.Error("The space group {} cannot describe this cell: a={:.3f} b={:.3f} c={:.3f} "
                             "alpha={:.2f} beta={:.2f} gamma={:.2f} is not left invariant by the group's "
                             "own operators (metric violation {:.3f}, tolerance {:.3f}), so its symmetry "
                             "axes do not run along the axes the group puts them on. Merging would count "
                             "the possible reflections in one frame and the observed ones in another - a "
                             "completeness above 100% is the usual symptom. Merge in a group this cell "
                             "has, or reprocess the images with --mode mx.",
                             merge_sg->xhm(), uc.a, uc.b, uc.c, uc.alpha, uc.beta, uc.gamma,
                             violation, MAX_METRIC_VIOLATION);
                throw RugnuxInputFailed{EXIT_FAILURE};
            }
        }

        // The cell form, the relabel, the ice rings and the ambiguity are MergeStills' (below). A still keeps the
        // resolution of its own lattice, as --mode mx merges it.
        size_t n_reflections = 0, n_images = 0;
        for (const auto &o : reflections)
            if (!o.Empty()) {
                n_reflections += o.Size();
                ++n_images;
            }
        logger.Info("Read {} reflections from {} images", n_reflections, n_images);

        // Ice-ring handling, as the full pipeline does it (Rugnux.cpp): flag reflections on a
        // hexagonal-ice powder ring so scaling skips them while the merge keeps them. The flag is not
        // stored per reflection, so it has to be recomputed here from the resolution just assigned -
        // otherwise --scale re-scales a dataset the writing run had scaled without those reflections,
        // and the per-image scales come out of a different fit than the ones in the file.
        const float ice_width = SpotFindingSettings().ice_ring_width_Q_recipA;
        // ...and gated the same way, on the per-image ice score the writing run stored in the file, so
        // --scale reaches the same verdict on the same data as the pipeline that produced it.
        double ice_sum = 0.0;
        size_t ice_n = 0;
        for (const float s : ice_ring_score)
            if (std::isfinite(s)) {
                ice_sum += s;
                ++ice_n;
            }
        const float ice_min_score = experiment.GetScalingSettings().GetIceMinScore();
        // ...and the spot channel, pooled over the run exactly as the full pipeline pools it.
        double ring_sum = 0.0, ctrl_sum = 0.0;
        for (const float v : spot_count_ice_rings)
            if (std::isfinite(v)) ring_sum += v;
        for (const float v : spot_count_ice_control)
            if (std::isfinite(v)) ctrl_sum += v;
        // Empty control + spots on the rings = the strongest ice evidence, not its absence.
        const double ice_spot_ratio = ctrl_sum > 0.0 ? ring_sum / ctrl_sum : (ring_sum > 0.0 ? 1.0e3 : 0.0);
        const float ice_min_spot_ratio = experiment.GetScalingSettings().GetIceMinSpotRatio();
        // A channel the file does not record is no evidence of ice, as in the full pipeline.
        const bool ice_present = (ice_n > 0 && ice_sum / static_cast<double>(ice_n) >= ice_min_score)
            || (ice_min_spot_ratio > 0.0f && ice_spot_ratio >= ice_min_spot_ratio);
        const bool flag_ice = experiment.IsDetectIceRings() && ice_present;
        if (experiment.IsDetectIceRings() && !ice_present) {
            logger.Info("Ice-ring handling: measured ice score {:.2f} and spot ratio {:.2f} below the "
                        "gates ({:.2f} / {:.2f}), no ice detected - ice-ring handling skipped entirely",
                        ice_sum / static_cast<double>(ice_n), ice_spot_ratio, ice_min_score,
                        ice_min_spot_ratio);
        }

        console->OnStep("Scaling and merging");
        const auto scale_start = std::chrono::steady_clock::now();
        std::vector<MergedReflection> merged_reflections;
        MergeStatistics merged_statistics;
        double error_model_isa = 0.0;
        bool error_model_isa_resolved = true;
        std::optional<double> resolution_fit_A;   // CC1/2 crossing, without the one-shell extension
        double error_model_a = 0.0;
        double error_model_b = 0.0;
        double error_model_c = 0.0;
        std::optional<MergeStatistics> reference_statistics;   // --report-resolution

        // The stills merge of --mode mx (StillsScaleMerge)
        StillsMergeOutput so;   // the stills merge, with its analyses (AnalyseStillsMerge)
        ProcessResult scale_result;   // what the report is written from, filled as --mode mx fills its own
        {
            // The stills merge, as a live collection makes it (StillsLiveMerge.h): --live-checkpoints replays
            // the frames in image order through the checkpoints a live run would make.
            if (!live_checkpoints.empty() && !reference_data.empty())
                throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                                      "--live-checkpoints takes no reference");
            // --stills-width-from: the frames as if predicted through another run's window, their partiality
            // from its rocking width - so that two runs are merged with one width model.
            std::optional<StillsRunWidth> run_width = dataset->stills_run_width;
            if (!stills_width_from.empty()) {
                if (std::filesystem::is_regular_file(stills_width_from)) {
                    JFJochHDF5Reader width_reader;
                    width_reader.ReadFile(stills_width_from);
                    run_width = width_reader.GetDataset()->stills_run_width;
                    if (!run_width)
                        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                                              stills_width_from + " records no stills rocking width");
                } else {
                    // The width as the log prints it: constant (1/A), angular (deg), bandwidth (FWHM), and the
                    // radial scale of the curve's centre less one, which defaults to 0.
                    std::vector<double> v;
                    std::stringstream ss(stills_width_from);
                    for (std::string tok; std::getline(ss, tok, ',');)
                        v.push_back(parse_double_arg(tok.c_str(), "--stills-width-from", logger));
                    if (v.size() != 3 && v.size() != 4) {
                        logger.Error("--stills-width-from takes a _process.h5 or constant,angular,bandwidth"
                                     "[,radial scale - 1]");
                        throw RugnuxInputFailed{EXIT_FAILURE};
                    }
                    run_width = StillsRunWidth{.gamma0 = v[0], .gamma_e = v[1] * PI / 180.0,
                                               .bandwidth_sigma = v[2] / 2.3548,
                                               .radial_scale = 1.0 + (v.size() == 4 ? v[3] : 0.0)};
                }
                const double k = stills_window_sigmas_arg.value_or(ProcessConfig{}.stills_window_sigmas);
                logger.Info("Rocking width from {}: {:.2e} 1/A + {:.3f} deg angular + {:.4f} bandwidth (FWHM), "
                            "centred at radial scale {:+.2e}; {} reflections outside its {:.1f}x window left out",
                            stills_width_from, run_width->gamma0, run_width->gamma_e * 180.0 / PI,
                            run_width->bandwidth_sigma * 2.3548, run_width->radial_scale - 1.0,
                            LeaveOutsideWindow(reflections, *run_width, k), k);
            }
            if (live_checkpoints.empty()) {
                const std::clock_t c0 = std::clock();
                so = MergeStills(experiment, reflections, dataset->stills_given_cell, run_width,
                                 reference_data, flag_ice, ice_width, nthreads, logger, stills_spill);
                logger.Debug("Stills merge {:.2f} s, {:.1f} CPU s", so.seconds,
                             static_cast<double>(std::clock() - c0) / CLOCKS_PER_SEC);
            }
            else
                so = ReplayLiveStillsMerge(experiment, reflections, dataset->stills_given_cell,
                                           run_width, flag_ice, ice_width, live_checkpoints,
                                           live_final_full, nthreads, logger);
            experiment.ImagesPerTrigger(static_cast<int64_t>(so.images));
            for (size_t k = 0; k < input_counts.size(); ++k) {
                auto &c = input_counts[k];
                const auto &merged = so.merge.statistics.image_merged;
                c.merged = std::count(merged.begin() + input_first_frame[k], merged.begin() + input_first_frame[k + 1],
                                      uint8_t{1});
                logger.Info("Input {}: {} of {} indexed crystals merged, {} left out, from {}", k + 1, c.merged,
                            c.indexed, c.indexed - c.merged, c.file);
            }
            auto &sm = so.merge;
            merged_reflections = std::move(sm.merged);
            merged_statistics = std::move(sm.statistics);
            reference_statistics = std::move(sm.reference_statistics);
            resolution_fit_A = sm.resolution_fit_A;
            error_model_isa = sm.isa;
            error_model_isa_resolved = sm.isa_resolved;
            error_model_a = sm.a;
            error_model_b = sm.b;
            error_model_c = sm.c;
        }

        logger.Info("Scale + merge completed in {:.2f} s ({} unique reflections)",
                    std::chrono::duration<double>(std::chrono::steady_clock::now() - scale_start).count(),
                    merged_reflections.size());

        console->OnNote(fmt::format("{} unique reflections to {:.2f} A", merged_reflections.size(),
                                    merged_statistics.overall.d_min));
        console->OnStep("Analyses");

        // Space-group determination lives in the full rugnux pipeline; --scale only consumes a space
        // group (from the file or -S) and merges in it.
        const bool fixed_space_group = space_group || experiment.GetGemmiSpaceGroup().has_value();
        if (!fixed_space_group)
            logger.Warning("No space group in the input file or on the command line - merged in P1. "
                           "Re-run rugnux (which determines and stores the space group) or pass "
                           "-S to scale and merge in the correct symmetry.");

        // From here on what --mode mx does after its stills merge (Rugnux::ScaleMergeAndSymmetry), on this merge: the
        // files' setting, the analyses (MergeAnalyses.h), the model step (ModelStage.h), the files (WriteRugnuxOutputs)
        // and the report.
        scale_result.outputs = std::make_shared<RugnuxOutputs>();
        scale_result.consensus_cell = experiment.GetUnitCell();
        scale_result.space_group = experiment.GetGemmiSpaceGroup();
        // Every relabelling of the merge since it was made, and the one the report states
        gemmi::Op merge_to_written = gemmi::Op::identity();
        gemmi::Op determined_to_written = gemmi::Op::identity();
        // A change of basis of the same cell (a relabelling of its axes): the integrated reflections, their lattices
        // and the cell go across together
        const auto reseat_integrated = [&](const gemmi::Op &cob) {
            const gemmi::Mat33 basis = BasisMatrix(cob);
            const gemmi::Op hkl = HklOperator(cob);
            ParallelFor(static_cast<int>(reflections.size()), nthreads, [&](int o) {
                auto &io = reflections[o];
                io.latt = io.latt.Multiply(basis);
                io.ForEachReflection([&](auto &r) {
                    const gemmi::Op::Miller h = hkl.apply_to_hkl({{r.h, r.k, r.l}});
                    r.h = h[0]; r.k = h[1]; r.l = h[2];
                });
            });
            scale_result.consensus_cell = CellInBasis(*scale_result.consensus_cell, cob);
        };
        // The files put on other axes: the merge (or `relabelled`, the merge already moved), the observations, the
        // group and the free set, which is a function of the written index (RfreeFlags.h)
        const auto relabel_output = [&](const gemmi::Op &cob, const char *source,
                                        std::vector<MergedReflection> *relabelled) {
            scale_result.setting_source = source;
            if (cob == gemmi::Op::identity())
                return;
            const gemmi::SpaceGroup *moved = SpaceGroupInBasis(experiment.GetSpaceGroupOrP1(), cob);
            if (moved == nullptr) {
                logger.Warning("No setting of {} is reached by the change of basis {}; the files keep "
                               "the axes the group was determined on",
                               experiment.GetSpaceGroupOrP1().xhm(), IndexTriplet(HklOperator(cob)));
                return;
            }
            const gemmi::Op hkl = HklOperator(cob);
            if (relabelled == nullptr)
                merged_reflections = ReindexMergedIntoAsu(merged_reflections, hkl, experiment.GetSpaceGroupOrP1(),
                                                          *moved, experiment.GetScalingSettings().GetMergeFriedel());
            else
                merged_reflections = std::move(*relabelled);
            reseat_integrated(cob);
            if (moved->centring_type() != experiment.GetSpaceGroupOrP1().centring_type())
                scale_result.consensus_centering = moved->centring_type();
            experiment.SetSpaceGroup(*moved);
            scale_result.space_group = *moved;
            ChangeBasis(scale_result.tncs, cob);
            if (relabelled == nullptr)
                AssignRfreeFlags(merged_reflections, *moved, experiment.GetScalingSettings().GetRfreeFraction(), 500,
                                 scale_result.consensus_cell, nthreads);
            merge_to_written = merge_to_written.combine(hkl);
            determined_to_written = determined_to_written.combine(hkl);
            scale_result.setting_operator = IndexTriplet(determined_to_written);
            const auto &uc = *scale_result.consensus_cell;
            logger.Info("Written in {} (setting chosen by {}): reindexed by {} to a={:.3f} b={:.3f} c={:.3f} "
                        "alpha={:.2f} beta={:.2f} gamma={:.2f}", moved->xhm(), source,
                        IndexTriplet(hkl), uc.a, uc.b, uc.c, uc.alpha, uc.beta, uc.gamma);
        };
        // No reference: the standard setting, or the one asked for with -S / -C, as --mode mx writes it. A model that
        // fits can still move it below.
        if (reference_data.empty() && experiment.GetGemmiSpaceGroup().has_value()) {
            const gemmi::SpaceGroup sg = *experiment.GetGemmiSpaceGroup();
            const gemmi::SpaceGroup *target = space_group != nullptr && space_group->number == sg.number
                                              ? space_group : nullptr;
            relabel_output(ChooseOutputSetting(*scale_result.consensus_cell, sg, target, fixed_reference_unit_cell),
                           fixed_reference_unit_cell ? "CELL"
                           : target != nullptr && !target->is_reference_setting() ? "SPACE_GROUP" : "STANDARD",
                           nullptr);
        }

        // The model step, as --mode mx makes it (ModelStage.h)
        ProcessConfig model_config;
        model_config.nthreads = nthreads;
        model_config.model = model;
        model_config.force_mr = !mr_model.empty();
        model_config.refine = refine_model;
        model_config.refine_solvent = refine_solvent;
        model_config.restraints = restraints;
        model_config.reference_data = reference_data;
        model_config.reference_has_free_flags = reference_has_free_flags;
        model_config.free_flags = free_flags_data;
        model_config.provenance = output_provenance;
        if (split) {
            model_config.group_names = image_groups.names;
            model_config.reference_group = image_groups.reference;
        }
        std::ostringstream stats_text;
        std::string ambiguity_warning_text;
        bool model_predicted = false;
        std::optional<gemmi::SpaceGroup> model_group;
        if (model) {
            const SearchModel m = PrepareSearchModel(*model);
            model_predicted = m.failure_reason.empty() && m.predicted;
            if (const gemmi::SpaceGroup *sg = m.st.find_spacegroup(); sg != nullptr && m.st.cell.is_crystal())
                model_group = *sg;
        }
        const std::optional<gemmi::SpaceGroup> user_fixed_sg =
                space_group != nullptr ? std::optional<gemmi::SpaceGroup>(*space_group) : std::nullopt;
        ModelStage stage(ModelStageContext{
                .config = model_config, .experiment = experiment, .result = scale_result,
                .merged = merged_reflections, .statistics = merged_statistics,
                .model_predicted = model_predicted, .model_group = model_group, .user_fixed_sg = user_fixed_sg,
                .ambiguity_warning_text = ambiguity_warning_text,
                .merge_to_written = merge_to_written, .determined_to_written = determined_to_written,
                .reseat_integrated = reseat_integrated,
                .relabel_output = relabel_output,
                .phase = [](const std::string &) {},
                .step = [&](const std::string &title) { console->OnStep(title); },
                .note = [&](const std::string &text) { console->OnNote(text); },
                .release_merge_engine = [] { return size_t{0}; },
                .merge_engine_bytes = [] { return size_t{0}; },
                .forecast_card = RoleCard(0, 1, get_gpu_count())}, logger);
        stage.MakeHypothesisMerges(!output_prefix.empty());
        const bool model_run = model && !output_prefix.empty() && scale_result.consensus_cell;
        stage.StartBeside(model_run, 0);

        // The analyses, in --mode mx's order (Rugnux::ScaleMergeAndSymmetry)
        const auto &twin_sg_opt = experiment.GetGemmiSpaceGroup();
        const gemmi::SpaceGroup *twin_sg = twin_sg_opt ? &*twin_sg_opt : nullptr;
        const gemmi::UnitCell twin_cell(*scale_result.consensus_cell);
        // Translational pseudo-symmetry first: its verdict is an input to the twinning analysis
        scale_result.tncs = AnalyzeTranslationalNCS(merged_reflections, twin_cell, twin_sg, 30, 0, nthreads);
        if (scale_result.tncs.detected)
            logger.Warning("Translational pseudo-symmetry: Patterson off-origin peak {:.1f}% of the "
                           "origin at ({:.3f}, {:.3f}, {:.3f}), {:.1f} A - declare it to the "
                           "molecular-replacement program",
                           scale_result.tncs.peak_percent, scale_result.tncs.vector_frac[0],
                           scale_result.tncs.vector_frac[1], scale_result.tncs.vector_frac[2],
                           scale_result.tncs.vector_length_A);
        scale_result.twinning = AnalyzeTwinning(merged_reflections, twin_sg, 20,
                                                TranslationalNCSVectorForLTest(scale_result.tncs),
                                                twin_sg ? twin_sg->centring_type() : 'P', &twin_cell);
        if (scale_result.tncs.measurable)
            stats_text << TranslationalNCSToText(scale_result.tncs) << "\n";
        stats_text << TwinningAnalysisToText(scale_result.twinning) << "\n";
        const auto goniometer = experiment.GetGoniometer();
        // Stills: the indexing ambiguity was resolved per crystal (MergeStills), against the data or the reference
        if (so.ambiguity.crystals > 0) {
            scale_result.ambiguity_reference_free = true;
            scale_result.ambiguity_reference_free_applied = reference_data.empty();
            scale_result.ambiguity_crystals = so.ambiguity.crystals;
            scale_result.ambiguity_reindexed = reference_data.empty() ? so.ambiguity.reindexed
                                                                      : so.ambiguity.reference_overruled;
            scale_result.ambiguity_separation_sigma = so.ambiguity.median_sigma;
            scale_result.ambiguity_decided_fraction = so.ambiguity.decided_fraction;
        }
        if (twin_sg != nullptr)
            ambiguity_warning_text = IndexingAmbiguityAdvisory(merged_reflections, *scale_result.consensus_cell,
                                                               *twin_sg, !reference_data.empty() || so.ambiguity.crystals > 0,
                                                               false, nthreads, scale_result,
                                                               stats_text, logger);
        // Dataset-wide Wilson B-factor estimate (like XDS's WILSON LINE B): diagnostic only
        {
            const GlobalWilsonB wilson = CalcGlobalWilsonB(merged_reflections);
            merged_statistics.wilson_b = wilson.b;
            merged_statistics.wilson_b_correlation = wilson.correlation;
            merged_statistics.wilson_b_d_low_A = wilson.d_low_A;
            merged_statistics.wilson_b_d_high_A = wilson.d_high_A;
            if (std::isfinite(wilson.b) && wilson.b > 0.0)
                logger.Info("Wilson B-factor estimate: {:.2f} A^2 (correlation {:.3f}, {} shells, fitted over "
                            "{:.2f}-{:.2f} A)", wilson.b, wilson.correlation, wilson.n_shells, wilson.d_low_A,
                            wilson.d_high_A);
        }
        // The amplitudes: French-Wilson with the anisotropic Wilson prior fitted to the merge alone, as --mode mx
        {
            FrenchWilsonOptions fw_opts;
            fw_opts.num_threads = nthreads;
            fw_opts.anisotropy_hkl = AnisotropyPriorHKL(merged_reflections, twin_cell, twin_sg);
            ApplyFrenchWilson(merged_reflections, experiment.GetSpaceGroupOrP1(), fw_opts);
        }
        // Diffraction anisotropy: it describes the data and corrects no intensity
        {
            AnisotropyRunInfo aniso_run;
            if (merged_statistics.sweep_quality.measured && merged_statistics.sweep_quality.sweep_deg > 0.0f)
                aniso_run.observed_rotation_deg = merged_statistics.sweep_quality.sweep_deg;
            aniso_run.dose_term_in_scale_model = experiment.GetScalingSettings().GetCorrectionSurfaces();
            aniso_run.radiation_damage_relative_b = merged_statistics.radiation_damage_delta_b;
            aniso_run.nthreads = nthreads;
            merged_statistics.anisotropy = AnalyzeAnisotropy(
                    merged_reflections,
                    ScaledObservations(reflections, false, twin_sg,
                                       goniometer ? goniometer->GetWedge_deg() : 0.0f, 0.5, nthreads),
                    twin_cell, twin_sg, aniso_run);
        }
        const auto finish_analyses = [&] {
            stats_text << AnisotropyToText(merged_statistics.anisotropy) << "\n";
            stats_text << merged_statistics;
            scale_result.merge_statistics_text = stats_text.str();
            scale_result.has_merge_statistics = true;
            scale_result.merge_statistics = merged_statistics;
            logger.Info("Merging statistics:\n{}", scale_result.merge_statistics_text);
        };
        scale_result.reference_merge_statistics = reference_statistics;
        scale_result.merged_i_sigma = MergedISigmaSample(merged_reflections);
        scale_result.has_reference = !reference_data.empty();
        MatchReferenceFreeFlags(merged_reflections, reference_data, reference_has_free_flags,
                                experiment.GetSpaceGroupOrP1(), scale_result, logger);

        // The model placed, the files' frame settled by it
        stage.Place(finish_analyses);
        experiment.SetUnitCell(scale_result.consensus_cell);

        stage.ReportSymmetryHypotheses();
        stage.Refine();

        console->OnStep("Writing files");
        // Unmerged observations (this tail is stills only): written only where asked for, those of the integrated
        // observations, with the partiality and the per-image scale left for the reading program, and refused before
        // the file is opened past the rows an MTZ file can count. Without an output prefix there is nowhere to put it.
        if (RugnuxExportUnmerged(export_unmerged, false) && !output_prefix.empty()) {
            const std::string path = output_prefix + "_unmerged.mtz";
            const size_t rows = StillsUnmergedMtzRows(reflections, *experiment.GetUnitCell(), experiment, nthreads);
            if (rows > MTZ_MAX_ROWS)
                logger.Error("{}", UnmergedMtzRefusal(rows));
            else {
                WriteUnmergedMtzReflections(reflections, *experiment.GetUnitCell(), experiment, true,
                                            output_provenance, path, nthreads, nullptr,
                                            StillsUnmergedMtzWindow(rows, stills_spill));
                logger.Info("Unmerged observations written to {}", path);
            }
        }

        const ErrorModelReport em_report{
                error_model_isa > 0 && error_model_isa_resolved
                        ? fmt::format("{:.2f}", error_model_isa) : "?",
                std::string(),
                error_model_a > 0 ? fmt::format("{:.3f}", error_model_a) : std::string(),
                error_model_b > 0 ? fmt::format("{:.4e}", error_model_b) : std::string(),
                error_model_c > 0 ? fmt::format("{:.4e}", error_model_c) : std::string()};
        if (!output_prefix.empty()) {
            scale_result.outputs->merged = MergedOutput{"", MergedMtzTable(merged_reflections, *scale_result.consensus_cell,
                                                                           experiment, output_provenance),
                                                        merged_reflections, *scale_result.consensus_cell, experiment,
                                                        merged_statistics, em_report, scale_result.twinning};
            stage.Files(em_report);
            if (split) {
                scale_result.outputs->groups = MergeStillsGroups(
                        experiment, reflections, image_groups.group, image_groups.names, so.merge.error_model,
                        merged_reflections, *scale_result.consensus_cell, twin_sg, reference_data, output_provenance,
                        em_report, scale_result.twinning, nthreads, logger, stills_spill);
                stage.Groups([&] {
                    const std::string &ref = image_groups.names[image_groups.reference];
                    return MergeStillsGroups(
                            experiment, reflections, HalvesOf(image_groups.group, image_groups.reference),
                            {ref + "_half1", ref + "_half2"}, so.merge.error_model, merged_reflections,
                            *scale_result.consensus_cell, twin_sg, reference_data, output_provenance, em_report,
                            scale_result.twinning, nthreads, logger, stills_spill);
                });
            }
        }

        // The per-image table of this merge: which input and image each row is, the scaling columns and whether
        // the image's observations are in the merged data, and whether the run that wrote the file indexed it.
        // The rest of that run's per-image analysis is not re-read, so its columns are nan.
        if (!output_prefix.empty()) {
            PerImagePlot plot;
            plot.image_count = reflections.size();
            plot.dataset.resize(plot.image_count);
            plot.image.resize(plot.image_count);
            plot.angle_deg.assign(plot.image_count, NAN);
            for (size_t k = 0; k + 1 < input_first_frame.size(); ++k) {
                plot.dataset_files.push_back(std::filesystem::absolute(input_files[k]).lexically_normal().string());
                for (size_t i = input_first_frame[k]; i < input_first_frame[k + 1]; ++i) {
                    plot.dataset[i] = static_cast<int>(k) + 1;
                    plot.image[i] = static_cast<int64_t>(i - input_first_frame[k]);
                    if (goniometer)
                        plot.angle_deg[i] = goniometer->GetAngle_deg(static_cast<float>(plot.image[i]))
                                            + goniometer->GetWedge_deg() / 2.0f;
                }
            }
            const ScalingResult scaling(reflections);
            plot.scale_g = scaling.image_scale_g;
            plot.mosaicity_deg = scaling.mosaicity_deg;
            plot.cc_to_merge = scaling.image_cc;
            plot.cc_n = scaling.image_cc_n;
            plot.frame_disposition = merged_statistics.sweep_quality.frame_disposition;
            plot.merged = merged_statistics.image_merged;
            plot.indexed = image_indexed;
            plot.bkg_estimate = bkg_estimate;
            plot.resolution_A = resolution_estimate;
            plot.spot_count = spot_count;
            scale_result.outputs->plot = std::move(plot);
            WriteRugnuxOutputs(scale_result, output_prefix, output_provenance, nthreads, logger);
        }

        // --mode scale re-merges stored reflections, so it determines a merging result and gets the
        // same report. It has no image pass of its own; fill the parts that exist here.
        scale_result.images_processed = input_files.size() > 1 ? reflections.size() : reader.GetNumberOfImages();
        scale_result.scale_inputs = input_counts;
        scale_result.images_integrated = static_cast<int64_t>(n_images);
        if (image_indexed_known)
            scale_result.images_indexed = std::ranges::count_if(image_indexed, [](float v) { return v > 0.0f; });
        scale_result.powder_measured = false;   // in a pre-scan of the images, which this run has none of
        scale_result.spot_resolution_estimate_A = SpotResolutionEstimate(resolution_estimate);
        scale_result.used_beam_x_pxl = experiment.GetBeamX_pxl();
        scale_result.used_beam_y_pxl = experiment.GetBeamY_pxl();
        scale_result.used_distance_mm = experiment.GetDetectorDistance_mm();
        // The tilt and the direct beam belong with them: the reader restores the poni rotations from
        // the input file's transformations chain, so they are known here. Left unset they stayed at
        // their zero-initialised default and the report asserted a FLAT detector on tilted data - a
        // measurement that was never made, in a block a user is invited to POST back to the
        // instrument. Same fill as the end of the per-image pass in Rugnux.cpp, from the same
        // experiment, so the four numbers describe ONE geometry.
        {
            const auto &g = experiment.GetDiffractionGeometry();
            constexpr double DEG = 180.0 / PI;
            scale_result.used_detector_tilt_deg = {g.GetPoniRot1_rad() * DEG, g.GetPoniRot2_rad() * DEG,
                                                   g.GetPoniRot3_rad() * DEG};
            const auto direct = g.GetDirectBeam_pxl();
            scale_result.used_direct_beam_x_pxl = direct.first;
            scale_result.used_direct_beam_y_pxl = direct.second;
        }
        scale_result.error_model_isa = error_model_isa;
        scale_result.error_model_isa_resolved = error_model_isa_resolved;
        scale_result.error_model_a = error_model_a;
        scale_result.error_model_b = error_model_b;
        scale_result.error_model_c = error_model_c;
        scale_result.resolution_fit_A = resolution_fit_A;
        provenance.wall_time_s = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - invocation_start).count();
        logger.Info("Total wall time: {:.2f} s", provenance.wall_time_s);
        const ReportDocument doc = WriteResultReport(output_prefix, input_file, experiment, scale_result, logger,
                                                     provenance);
        console->Finish();
        PrintSummary(*console, doc, output_prefix, files_since, provenance.wall_time_s);
        return 0;
    }

    uint64_t total_images_in_file = reader.GetNumberOfImages();
    if (end_image < 0 || end_image > total_images_in_file)
        end_image = total_images_in_file;

    if (image_stride < 0) {
        logger.Error("Image stride cannot be negative");
        throw RugnuxInputFailed{EXIT_FAILURE};
    }

    if (image_stride == 0) {
        logger.Error("Image stride cannot be zero");
        throw RugnuxInputFailed{EXIT_FAILURE};
    }

    // Round UP: the worker loop walks ordinals until start + ordinal * stride reaches end_image, so a
    // stride that does not divide the range evenly still processes a final partial step. Rounding down
    // here would size the per-image arrays one short of the ordinals that index them.
    int images_to_process = (end_image - start_image + image_stride - 1) / image_stride;

    if (images_to_process <= 0) {
        // A run that processed nothing has not done what it was asked: scripts and the battery read the
        // exit code, and 0 here reported a run with no output as a success.
        logger.Error("No images to process (Start: {}, End: {} Stride: {}, Total: {})", start_image, end_image,
            image_stride, total_images_in_file);
        return EXIT_FAILURE;
    }

    // 2. Setup Experiment & Components
    experiment = DiffractionExperiment(dataset->experiment);
    // A file holding several scans: the goniometer of the scan this run's frames start in.
    for (const auto &scan: dataset->scans)
        if (start_image >= scan.first_image && start_image < scan.first_image + scan.images)
            experiment.Goniometer(scan.goniometer);

    // Geometry overrides (default: keep the value stored in the input file). Applied before the
    // azimuthal-integration settings are derived, which depend on the geometry.
    if (beam_x) experiment.BeamX_pxl(beam_x.value());
    if (beam_y) experiment.BeamY_pxl(beam_y.value());
    if (detector_distance_mm) experiment.DetectorDistance_mm(detector_distance_mm.value());
    if (wavelength_A && mode != RugnuxMode::Scale)
        experiment.IncidentWavelength_A(wavelength_A.value(), experiment.IsElectronSource());
    if (pixel_size_um) experiment.Detector().PixelSize_um(pixel_size_um.value());
    if (saturation_value) experiment.Detector().SaturationLimit(static_cast<int64_t>(std::ceil(saturation_value.value())));
    if (rot1_rad) experiment.PoniRot1_rad(rot1_rad.value());
    if (rot2_rad) experiment.PoniRot2_rad(rot2_rad.value());
    if (rot3_rad) experiment.PoniRot3_rad(rot3_rad.value());
    // The discrete part of the detector orientation, which the file does not state for a detector this
    // system did not assemble. Never derived from rot3 - it says how the image is stored, and a fitted
    // angle must not change that.
    if (detector_mirror_y || detector_quarter_turns != 0)
        experiment.Detector().ImageOrientation(
                DetectorOrientation(detector_mirror_y, detector_quarter_turns));
    // Where the modules are, if given: after the geometry above, which a geometry file's panels are laid
    // relative to.
    if (!module_geometry_file.empty()) {
        try {
            DetectorModules modules;
            if (module_geometry_file.ends_with(".geom")) {
                std::vector<std::string> ignored;
                modules = crystfel::ModulesOnImage(crystfel::Read(module_geometry_file, ignored),
                                                   experiment.GetBeamX_pxl(), experiment.GetBeamY_pxl());
            } else {
                std::unique_lock ul(hdf5_mutex);
                HDF5ReadOnlyFile file(module_geometry_file);
                modules = ReadNXmxModules(file, experiment.GetPixelSize_mm() / 1000.0,
                                          experiment.GetDiffractionGeometry().GetOrientation());
            }
            if (modules.empty()) {
                logger.Error("--module-geometry {} describes fewer than two modules", module_geometry_file);
                throw RugnuxInputFailed{EXIT_FAILURE};
            }
            for (const auto &m: modules.Get())
                if (m.x0 < 0 || m.y0 < 0 || m.x0 + m.width > experiment.GetXPixelsNum()
                    || m.y0 + m.height > experiment.GetYPixelsNum()) {
                    logger.Error("--module-geometry {}: a module lies outside the {} x {} image", module_geometry_file,
                                 experiment.GetXPixelsNum(), experiment.GetYPixelsNum());
                    throw RugnuxInputFailed{EXIT_FAILURE};
                }
            experiment.Modules(modules);
            logger.Info("--module-geometry: {} modules from {}", modules.size(), module_geometry_file);
        } catch (const std::exception &e) {
            logger.Error("Cannot read --module-geometry {}: {}", module_geometry_file, e.what());
            throw RugnuxInputFailed{EXIT_FAILURE};
        }
    }
    // Where a module placement file puts them (docs/RUGNUX_FORMATS.md, Module placement file): the modules are named by their readout
    // pixel 0 and axes in the image, so it has to be the same detector, assembled the same way.
    if (!module_placement_file.empty()) {
        try {
            experiment.Modules(ModulesPlaced(experiment.GetModules(), ReadModulePlacementFile(module_placement_file)));
            logger.Info("--module-placement: {} modules placed from {}", experiment.GetModules().size(),
                        module_placement_file);
        } catch (const std::exception &e) {
            logger.Error("Cannot use --module-placement {}: {}", module_placement_file, e.what());
            throw RugnuxInputFailed{EXIT_FAILURE};
        }
    }
    if (!experiment.GetModules().empty())
        logger.Info("Detector: {} modules{}", experiment.GetModules().size(),
                    experiment.GetModules().Moved() ? ", placed off the image's own grid" : "");
    // --polarization is applied after configure_offline_output below, which sets the rugnux default.

    // Calibrating from the run-summed profile needs the profile to be binned in azimuth - see
    // CALIBRATION_AZIM_BINS_DEFAULT. An explicit --azim-phi-bins always wins.
    if (mode == RugnuxMode::Calibration && calibration_method == CalibrationMethod::Rings
        && !azimuthal_bins.has_value())
        azimuthal_bins = CALIBRATION_AZIM_BINS_DEFAULT;

    // Azimuthal integration (default q-spacing 0.01 1/A, from AzimuthalIntegrationSettings): the profile
    // resolves the narrow ice rings for the ice-ring score. Shared by every mode that reads images.
    // -q / --azim-* / correction flags override; defaults come from the input file.
    {
        AzimuthalIntegrationSettings azint_settings = experiment.GetAzimuthalIntegrationSettings();
        if (min_q || max_q)
            azint_settings.QRange_recipA(min_q.value_or(azint_settings.GetLowQ_recipA()),
                                         max_q ? max_q : azint_settings.GetRequestedHighQ_recipA());
        if (q_spacing || q_bin_count || q_binning)
            azint_settings.QBinning(q_binning.value_or(QBinSpacing::Linear), q_spacing, q_bin_count);
        if (azimuthal_bins)
            azint_settings.AzimuthalBinCount(azimuthal_bins.value());
        if (polarization_correction)
            azint_settings.PolarizationCorrection(polarization_correction.value());
        if (solid_angle_correction)
            azint_settings.SolidAngleCorrection(solid_angle_correction.value());
        experiment.ImportAzimuthalIntegrationSettings(azint_settings);
        if (azint_settings.GetQBinSpacing() == QBinSpacing::Linear)
            logger.Info("Azimuthal integration: Q [{:.4f}, {:.4f}] 1/A, spacing {:.5f}, {} Q x {} azimuthal bins",
                        azint_settings.GetLowQ_recipA(), azint_settings.GetHighQ_recipA(),
                        azint_settings.GetQSpacing_recipA(), azint_settings.GetQBinCount(),
                        azint_settings.GetAzimuthalBinCount());
        else
            logger.Info("Azimuthal integration: Q [{:.4f}, {:.4f}] 1/A, log10 spacing, {} Q x {} azimuthal bins",
                        azint_settings.GetLowQ_recipA(), azint_settings.GetHighQ_recipA(),
                        azint_settings.GetQBinCount(), azint_settings.GetAzimuthalBinCount());
    }

    // --mode azint: azimuthal integration only (no spot finding / indexing / scaling). Rugnux reads
    // the geometry and azimuthal-integration settings configured above off the experiment.
    if (mode == RugnuxMode::Azint) {
        // As for --mode calibration below: the polarization factor is a rugnux analysis default and it
        // scales the profile this mode exists to produce, so apply the defaults and then let an explicit
        // --polarization override them. Without this the flag was parsed and then dropped on this path.
        ApplyRugnuxExperimentDefaults(experiment);
        if (polarization_factor) experiment.PolarizationFactor(polarization_factor.value());

        ProcessConfig config;
        config.mode = ProcessMode::AzimuthalIntegration;
        // The profiles stay in the stored units; the beam-stop search takes their noise at the gain
        ApplyRugnuxPixelGain(experiment, config.spot_finding, adu_per_photon);
        config.start_image = start_image;
        config.end_image = end_image;
        config.stride = image_stride;
        config.nthreads = nthreads;
    config.nthreads_auto = nthreads_auto;
        config.detect_beam_stop = detect_beam_stop;
        config.mask_beam_stop = mask_beam_stop;
        config.beam_center_check = beam_center_check;
        // The profiles go to <prefix>_process.h5, the output of this mode.
        std::optional<ProcessFileSink> sink;
        if (!output_prefix.empty())
            config.image_sink = &sink.emplace(output_prefix);

        Rugnux process(reader, experiment, *dataset->pixel_mask, config);
        const ActiveProcess active(process);
        std::signal(SIGINT, handle_sigint);

        ProcessResult result;
        try {
            result = process.Run(console.get());
        } catch (const std::exception &e) {
            logger.Error("Processing failed: {}", FailureText(e));
            throw RugnuxInputFailed{EXIT_FAILURE};
        }

        logger.Info("Processing time: {:.2f} s, frame rate {:.2f} Hz, throughput {:.2f} MB/s",
                    result.total_time_s, result.frame_rate_hz, result.throughput_MBs);
        if (result.cancelled)
            logger.Warning("Processing was cancelled after {} images", result.images_processed);
        console->Finish();
        console->Rule('=');
        PrintClosing(*console, output_prefix, files_since, console->Elapsed());
        return result.cancelled ? EXIT_INTERRUPTED : EXIT_SUCCESS;
    }

    // --mode calibration: fit the detector geometry to the calibrant's powder rings, measured over
    // every selected image, and write it as a PONI file.
    if (mode == RugnuxMode::Calibration) {
        // The ring search measures its windows in equal steps of Q.
        if (experiment.GetAzimuthalIntegrationSettings().GetQBinSpacing() != QBinSpacing::Linear) {
            logger.Error("--mode calibration needs linear Q bins (--azim-q-binning linear)");
            return 1;
        }
        // The same analysis defaults every other mode gets (configure_offline_output applies them for
        // the MX path further down). The polarization factor is one of them and it enters the summed
        // azimuthal profile the rings are measured in, so without this the CLI and the viewer's
        // "Analyze dataset", which always applies them, would fit slightly different ring positions.
        ApplyRugnuxExperimentDefaults(experiment);
        if (polarization_factor) experiment.PolarizationFactor(polarization_factor.value());

        ProcessConfig config;
        config.mode = ProcessMode::Calibration;
        config.calibration_method = calibration_method;
        config.calibration_refine_tilt = calibration_refine_tilt;
        // -C wins over --calibrant: a cell given on the command line IS the standard, and the built-in
        // table is only the convenience for the five that have names. -S, where it is given, supplies
        // the absences - without it the cell is taken as primitive, which for a centred standard would
        // open the ring list with a reflection that is not there and scale the whole calibration.
        std::string calibrant_label = calibrant;
        if (fixed_reference_unit_cell.has_value()) {
            config.calibrant_ring_q = space_group != nullptr
                    ? CalculateXtalRings(*fixed_reference_unit_cell, *space_group)
                    : CalculateXtalRings(*fixed_reference_unit_cell);
            calibrant_label = fmt::format("cell {:.4f},{:.4f},{:.4f},{:.3f},{:.3f},{:.3f} ({})",
                                          fixed_reference_unit_cell->a, fixed_reference_unit_cell->b,
                                          fixed_reference_unit_cell->c, fixed_reference_unit_cell->alpha,
                                          fixed_reference_unit_cell->beta, fixed_reference_unit_cell->gamma,
                                          space_group != nullptr ? space_group->hm : "assumed primitive");
            if (config.calibrant_ring_q.empty()) {
                logger.Error("The unit cell given with -C produces no rings");
                return 1;
            }
        } else {
            config.calibrant_ring_q = CalibrantRings(calibrant);
        }
        config.start_image = start_image;
        config.end_image = end_image;
        config.stride = image_stride;
        config.nthreads = nthreads;
    config.nthreads_auto = nthreads_auto;
        config.detect_beam_stop = detect_beam_stop;
        config.mask_beam_stop = mask_beam_stop;
        config.beam_center_check = beam_center_check;
        // No image sink: the .poni below is the output of this mode.

        // Ice-ring handling has no place in a calibration run and does active harm. Flagged spots are
        // sorted LAST by the spot budget (FilterSpotsByCount), so they are the first thrown away - which
        // for --calibrant ice discards exactly the spots being calibrated on, and for every other
        // standard discards whichever of its rings happen to fall in the fixed hexagonal bands.
        experiment.DetectIceRings(false);

        // Spot finding for --calibration spots. Indexing is off: a calibration wants the spot positions
        // and nothing else, and the calibrant is a powder with no lattice to index.
        config.spot_finding.enable = true;
        config.spot_finding.indexing = false;
        config.spot_finding.signal_to_noise_threshold = sigma_spot_finding;
        config.spot_finding.photon_count_threshold = photon_count_threshold_spot_finding;
        config.spot_finding.min_pix_per_spot = min_pix_per_spot.value_or(2);
        config.spot_finding.adaptive_threshold = adaptive_spots.value_or(true);
        config.spot_finding.high_resolution_limit = d_min_spot_finding;
        config.spot_finding.false_pixels_per_frame = false_pixels_per_frame;
        config.spot_finding.low_resolution_limit = d_max_spot_finding;
        experiment.MaxSpotCount(max_spot_count_override.value_or(RUGNUX_MAX_SPOT_COUNT));
        ApplyRugnuxPixelGain(experiment, config.spot_finding, adu_per_photon);

        logger.Info("Powder calibration: calibrant {} ({} rings), method {}, {} azimuthal bins, tilt {}",
                    calibrant_label, config.calibrant_ring_q.size(),
                    calibration_method == CalibrationMethod::Rings ? "rings" : "spots",
                    experiment.GetAzimuthalIntegrationSettings().GetAzimuthalBinCount(),
                    calibration_refine_tilt ? "refined" : "fixed");

        Rugnux process(reader, experiment, *dataset->pixel_mask, config);
        const ActiveProcess active(process);
        std::signal(SIGINT, handle_sigint);

        ProcessResult result;
        try {
            result = process.Run(console.get());
        } catch (const std::exception &e) {
            logger.Error("Calibration failed: {}", FailureText(e));
            return 1;
        }

        if (!result.calibration.has_value()) {
            logger.Error("Calibration produced no geometry");
            return 1;
        }
        const auto &cal = *result.calibration;
        const auto &g = cal.geometry;
        const DiffractionGeometry header = experiment.GetDiffractionGeometry();
        const float pxl_mm = g.GetPixelSize_mm();
        constexpr double RAD_TO_DEG = 180.0 / PI;

        // The calibration is its own summary: the geometry, what it is worth, and the verdict.
        console->Finish();
        console->Rule('=');
        const auto cal_line = [&](const std::string &text) {
            console->Line(" " + text);
            logger.Info("{}", text);
        };
        cal_line(fmt::format("Calibration:     {} ring points, rms {:.3f} px "
                             "(beam centre sigma {:.3f} px)",
                             cal.ring_points, cal.rms_radial_pxl, cal.beam_sigma_pxl));
        // What the rings said the distance was before the fit ran. The fit only converges from a few
        // per cent out, so this is what decides whether the run had a chance at all - and a large gap
        // from the header is the answer to the question the calibration was run to ask.
        if (cal.seed_distance_mm > 0.0f)
            cal_line(fmt::format("Ring seed:       distance {:.4f} mm from the rings themselves "
                                 "({:+.4f} mm from the header)",
                                 cal.seed_distance_mm,
                                 cal.seed_distance_mm - cal.header_distance_mm));
        else
            cal_line("Ring seed:       not measurable - the profile shows fewer than two rings");

        cal_line(fmt::format("PONI x:          {:.3f} px = {:.4f} mm  ({:+.3f} px from the header)",
                             g.GetBeamX_pxl(), g.GetBeamX_pxl() * pxl_mm,
                             g.GetBeamX_pxl() - header.GetBeamX_pxl()));
        cal_line(fmt::format("PONI y:          {:.3f} px = {:.4f} mm  ({:+.3f} px from the header)",
                             g.GetBeamY_pxl(), g.GetBeamY_pxl() * pxl_mm,
                             g.GetBeamY_pxl() - header.GetBeamY_pxl()));
        cal_line(fmt::format("Rot1:            {:+.6f} rad = {:+.4f} deg  ({:+.6f} rad from the header)",
                             g.GetPoniRot1_rad(), g.GetPoniRot1_rad() * RAD_TO_DEG,
                             g.GetPoniRot1_rad() - header.GetPoniRot1_rad()));
        cal_line(fmt::format("Rot2:            {:+.6f} rad = {:+.4f} deg  ({:+.6f} rad from the header)",
                             g.GetPoniRot2_rad(), g.GetPoniRot2_rad() * RAD_TO_DEG,
                             g.GetPoniRot2_rad() - header.GetPoniRot2_rad()));
        cal_line(fmt::format("Distance:        {:.4f} mm  ({:+.4f} mm from the header)",
                             g.GetDetectorDistance_mm(),
                             g.GetDetectorDistance_mm() - header.GetDetectorDistance_mm()));
        // The PONI is the point of normal incidence, which is what the .poni file wants; the direct beam
        // is where the beam actually lands, which is the number every other program reports as the beam
        // centre. They part company by distance*tan(rot) as soon as the detector is tilted, so print both.
        const auto [beam_x, beam_y] = g.GetDirectBeam_pxl();
        cal_line(fmt::format("Direct beam:     {:.3f}, {:.3f} px", beam_x, beam_y));

        // Where the spots put the beam, independently of everything above. The circle through them
        // reads nothing from the header, so it holds in exactly the regime the summed profile does not:
        // a profile binned about a badly wrong centre shows each ring smeared across its sectors, and no
        // amount of seeding recovers that - the fit then converges, prettily, on the wrong geometry.
        // Printed as a fact rather than gated on, because the reader can see at a glance whether two
        // methods that share no assumption agree.
        if (cal.spots_geometry)
            cal_line(fmt::format("Spot cross-check: the circle through the spots puts the beam at "
                                 "{:.1f}, {:.1f} px - {:.1f} px from the fitted centre",
                                 cal.spots_geometry->GetBeamX_pxl(),
                                 cal.spots_geometry->GetBeamY_pxl(),
                                 cal.spots_disagreement_pxl));

        // What the fit says about itself. The scatter line above is about the MEASUREMENTS; this is
        // about the PARAMETERS, and the two disagree exactly where the calibration is worth doubting:
        // a fit with few rings can sit tightly on the points it has while leaving the tilt free to
        // trade tens of pixels of beam centre for itself. The correlations name that trade - rot1
        // against the beam in x, rot2 against y - and approach 1 as the two stop being separable.
        if (const auto &u = cal.uncertainty; u.valid) {
            cal_line(fmt::format("Fit sigma:       PONI {:.3f}, {:.3f} px   distance {:.4f} mm",
                                 u.sigma_beam_x_pxl, u.sigma_beam_y_pxl, u.sigma_distance_mm));
            if (u.sigma_rot1_rad > 0.0 || u.sigma_rot2_rad > 0.0)
                cal_line(fmt::format("                 rot1 {:.4f} deg, rot2 {:.4f} deg   "
                                     "correlation with PONI {:+.3f} / {:+.3f}",
                                     u.sigma_rot1_rad * RAD_TO_DEG, u.sigma_rot2_rad * RAD_TO_DEG,
                                     u.corr_beam_x_rot1, u.corr_beam_y_rot2));
            else
                cal_line("                 tilt held fixed");
        } else {
            cal_line("Fit sigma:       not available - the fit is degenerate at its solution");
        }
        // Whether the tilt is a measurement or an artefact of a fit that could not tell it from the beam
        // centre. Reported either way: a declined tilt changes what the PONI means, and a kept one is
        // not a certified one - the estimator is limited by systematics rather than by this sigma.
        if (!calibration_refine_tilt) {
            cal_line("Tilt:            held at the header value (--no-refine-tilt)");
        } else if (cal.tilt_refined) {
            cal_line(fmt::format("Tilt:            refined; it stands {:.1f}x its own sigma",
                                 cal.tilt_significance));
        } else if (cal.tilt_significance > 0.0f) {
            cal_line(fmt::format("Tilt:            DECLINED and pinned - it came out at only "
                                 "{:.1f}x its own sigma, which is not a measurement of a tilt but "
                                 "of a shift of the beam centre", cal.tilt_significance));
        } else {
            // Distinct from the case above and worth saying so: there, the tilt was measured and found
            // too small to believe; here the fit could not measure it at all, because the rings it had
            // do not separate a tilt from a beam-centre shift in the first place.
            cal_line("Tilt:            DECLINED and pinned - these rings cannot separate a tilt "
                     "from a shift of the beam centre at all");
        }

        // Whether any of the above is a measurement. A calibration that hands back a number out of the
        // input file looks exactly like one that measured it - the same residual, the same sigmas, the
        // same four decimal places - so it has to be said outright.
        if (!cal.converged)
            cal_line("Verdict:         NOT A CALIBRATION - " + cal.reason);

        const std::string poni_path = output_prefix + ".poni";
        const std::string json_path = output_prefix + ".json";
        try {
            // The JSON FIRST, and ahead of anything the poni can refuse. It is the file that can state everything -
            // the verdict, the uncertainty, and a geometry a PONI has no fields for - so it must exist
            // even where the poni cannot be written, and it is wanted most exactly when the fit failed.
            // WritePoniFile refuses a detector whose image orientation a PONI cannot express; refusing
            // by throwing would otherwise take the JSON with it and leave a run whose own error text
            // says "the .json beside it carries the full geometry" beside no .json at all.
            WriteCalibrationJson(json_path, experiment, cal, calibrant_label,
                                 calibration_method == CalibrationMethod::Rings ? "rings" : "spots");
            // A .poni file states where the detector is and nothing else. It has no field for doubt, so
            // there is no honest way to write a geometry that is not a measurement into one - every
            // program that reads it downstream would read it as if it were.
            if (cal.converged)
                WritePoniFile(poni_path, experiment, g);
        } catch (const std::exception &e) {
            logger.Error("{}", e.what());
            return 1;
        }
        if (!cal.converged) {
            // Non-zero as well, because the caller this protects is a script, and a script reads the
            // exit code and not the ring statistics.
            logger.Error("Calibration did not converge: {}. Wrote {} with converged false; no {} was "
                         "written, because a PONI file cannot say that", cal.reason, json_path,
                         poni_path);
            return 1;
        }
        logger.Info("Wrote {} and {}", poni_path, json_path);
        console->Rule('-');
        PrintClosing(*console, output_prefix, files_since, console->Elapsed());
        return 0;
    }

    configure_offline_output(experiment, output_prefix);
    // configure_offline_output applies the rugnux analysis defaults, one of which is the polarization
    // factor, so an explicit --polarization has to land after it or it is silently overwritten.
    if (polarization_factor) experiment.PolarizationFactor(polarization_factor.value());
    // A space group stored in the data file is not the user's: only -S fixes one
    if (space_group == nullptr && experiment.GetGemmiSpaceGroup())
        logger.Info("Space group {} stored in the input file is ignored; -S fixes the space group",
                    experiment.GetGemmiSpaceGroup()->hm);
    ClearStoredCrystal(experiment);            // shared with the viewer; -S / -C below override it
    if (space_group != nullptr)
        experiment.SetSpaceGroup(*space_group);
    experiment.ImagesPerTrigger(images_to_process);

    // Re-determine the unit cell from scratch: discard any cell stored in the input file so
    // indexing is not biased by it. A stale or wrong stored cell otherwise resolves the indexing
    // algorithm to FFBIDX and drives it to the wrong lattice (e.g. a non-cubic cell for a cubic
    // crystal). A user-supplied -C cell still takes effect (clears to nullopt when absent).
    experiment.SetUnitCell(fixed_reference_unit_cell);

    // --refine-geometry defaults ON for stills: the geometry bundle-adjust anchors on the reference cell
    // (-C or a reference MTZ), or de novo on the cell a sample of the frames indexes to. It is a no-op for
    // rotation (which has its own two-pass). Explicit --refine-geometry[=N] still forces it on;
    // --refine-geometry=off opts out.
    if (!refine_geometry.has_value() && !refine_geometry_disabled) {
        const bool is_stills = force_still || !RugnuxRotationData(experiment);
        if (is_stills)
            refine_geometry = RUGNUX_REFINE_GEOMETRY_FRAMES;
    }

    experiment.MaxSpotCount(max_spot_count_override.value_or(RUGNUX_MAX_SPOT_COUNT));
    if (max_spot_count_override.has_value())
        logger.Info("Max spot count overridden to {}", max_spot_count_override.value());

    // X-ray bandwidth: CLI overrides the value carried in the dataset; otherwise
    // keep whatever the dataset provided (0 / none -> monochromatic).
    if (bandwidth_fwhm)
        experiment.BandwidthFWHM(bandwidth_fwhm);
    if (experiment.GetBandwidthFWHM())
        logger.Info("X-ray bandwidth FWHM set to {:.4f}", experiment.GetBandwidthFWHM().value());

    // Rotation vs stills. A dataset collected on a rotation goniometer is processed as rotation data
    // (two-pass indexing) by default; --force-still forces per-frame stills. The rotation flags
    // (-R / --force-rotation-lattice) still request rotation explicitly and
    // choose the first-pass size/lattice; at this point they show up as rotation_indexing already being set.
    // A stationary axis is stills (RugnuxRotationData).
    const bool has_goniometer = RugnuxRotationData(experiment);
    if (force_still) {
        if (rotation_indexing) {
            logger.Error("--force-still conflicts with -R / --force-rotation-lattice");
            throw RugnuxInputFailed{EXIT_FAILURE};
        }
        if (has_goniometer)
            logger.Info("--force-still: treating the rotation dataset as independent stills");
        // Without the axis, as on serial data: otherwise the prediction window, the mosaicity and the
        // unmerged export still read the frames as a sweep (summing neighbouring stills into one event).
        experiment.Goniometer(std::nullopt);
    } else if (!rotation_indexing && has_goniometer) {
        rotation_indexing = true;
        logger.Info("Dataset has a rotation goniometer axis: processing as rotation data (two-pass "
                    "indexing). Use --force-still to treat it as stills.");
    }

    // A stride cuts every rocking curve. The angles still come out right - the goniometer is shifted so
    // one ordinal is one stride - but a reflection's partials are then sampled every k-th frame, so the
    // combine sees a fraction of each event, the captured fraction collapses, and the partiality divides
    // by a width the sweep never delivered. There is no reading of a strided rotation sweep worth having,
    // so it is refused rather than processed into a plausible wrong answer.
    if (rotation_indexing && image_stride != 1) {
        logger.Error("-t/--stride {} cannot be used on rotation data: skipping frames cuts every "
                     "reflection's rocking curve, so the combined fulls and their partiality would be "
                     "measured over frames the sweep never recorded. Process the sweep whole, or select "
                     "a contiguous range with -s/-e. --mode azint and --force-still still take a stride.",
                     image_stride);
        throw RugnuxInputFailed{EXIT_FAILURE};
    }

    // Scaling and merging are on by default (run_scaling initialised true); --no-merge turns them off
    // for both rotation and stills, in which case only the per-image _process.h5 is written.

    // The finalist ledger is folded from a P1 merge, so a run that does no merging has
    // none to fold. Said here, where the flag that decided it is in hand: the pipeline's own decline
    // message sits inside the scaling block and is unreachable once that block is switched off, and
    // silence would read as "the ledger found nothing to report" rather than "it never ran".
    if (finalist_ledger_flag && !run_scaling)
        logger.Warning("No finalist ledger: --no-merge skips scaling and merging, and the ledger is "
                       "folded from a P1 merge. Drop --no-merge to get one.");

    // Configure Indexing
    IndexingSettings indexing_settings;
    indexing_settings.Algorithm(indexing_algorithm);
    if (min_indexed_spots) indexing_settings.ViableCellMinSpots(min_indexed_spots.value());
    indexing_settings.RotationIndexing(rotation_indexing);
    indexing_settings.GeomRefinementAlgorithm(refinement_algorithm);
    indexing_settings.IndexIceRings(index_ice_rings);
    indexing_settings.FixedLatticeSystem(fixed_lattice_system);
    if (fft_min_unit_cell_A) indexing_settings.FFT_MinUnitCell_A(fft_min_unit_cell_A.value());
    experiment.ImportIndexingSettings(indexing_settings);

    // --detect-ice-rings[=on|off] overrides the value carried in from the dataset (HDF5MetadataSource
    // sets DetectIceRings from the master file's detect_ice_rings key); with no flag the dataset stands.
    // Where the file says nothing at all, the default is the geometry's: on for rotation, off for
    // stills. A rotation sweep sits on the same rings for the whole run, so ice there is a coherent
    // systematic worth handling, and the ice-presence gate keeps it inert on a clean crystal; a serial
    // stills run has too few spots per image to spend any of them on flagging.
    experiment.DetectIceRings(detect_ice_rings.value_or(
            RugnuxDetectIceRings(dataset->file_detect_ice_rings, rotation_indexing)));

    // Scale-fulls refits the per-frame scale on the rotation combined fulls; on by default for rotation
    // data (where it lifts ISa substantially) and off for stills. --no-scale-fulls overrides.
    const bool scale_fulls = scale_fulls_arg.value_or(rotation_indexing);

    ScalingSettings scaling_settings = RugnuxDefaultScalingSettings(rotation_indexing);
    scaling_settings.ScaleFulls(scale_fulls);
    scaling_settings.SmoothGDegrees(smooth_g_deg_arg.value_or(scaling_settings.GetSmoothGDegrees()));
    scaling_settings.RelativeBDegrees(relative_b_deg_arg.value_or(0.0));   // opt-in only; default off
    if (no_scaling_corrections)
        scaling_settings.CorrectionSurfaces(false);
    scaling_settings.StillsPartialityRefine(!simple_stills_flag);
    scaling_settings.ExpectedVarianceMerge(!no_expected_variance_merge);
    if (ice_min_score_arg)
        scaling_settings.IceMinScore(static_cast<float>(*ice_min_score_arg));
    if (ice_min_spot_ratio_arg)
        scaling_settings.IceMinSpotRatio(static_cast<float>(*ice_min_spot_ratio_arg));
    if (d_min_scale_merge)
        scaling_settings.HighResolutionLimit_A(d_min_scale_merge.value());
    if (d_max_scale_merge)
        scaling_settings.LowResolutionLimit_A(*d_max_scale_merge > 0.0f
                                              ? std::optional<double>(*d_max_scale_merge) : std::nullopt);
    if (resolution_cutoff_method) scaling_settings.ResolutionCutoff(*resolution_cutoff_method);
    if (resolution_cc_target) scaling_settings.ResolutionCCTarget(*resolution_cc_target);
    if (report_shell_count) scaling_settings.ReportShellCount(*report_shell_count);
    if (report_resolution_arg)
        scaling_settings.ReportResolutionRange_A(
            ParseReportResolution(*report_resolution_arg, scaling_settings, logger));
    scaling_settings.MergeFriedel(!anomalous_mode);
    scaling_settings.MinPartiality(min_partiality_arg.value_or(scaling_settings.GetMinPartiality()));
    // Drop edge-of-sweep truncated fulls (rocking curve captured < this fraction) from the rot3d combine.
    // Defaults ON (0.7) for rotation - removes the low-capture fulls that inflate low-res R-meas and
    // slightly bias accuracy; off for non-rot3d (no combine). 0.7 (rather than 0.5) also strips the
    // partiality-extrapolated fulls that dominate the intensity second moment on weakly-diffracting
    // crystals, so the de-novo space-group search is no longer starved by the error-model I/sigma floor
    // (e.g. a weakly-diffracting F-cubic or hexagonal crystal recovers its true space group instead of
    // P1). An explicit --min-captured-fraction wins.
    scaling_settings.MinCapturedFraction(min_captured_fraction_arg.value_or(scaling_settings.GetMinCapturedFraction()));
    // Capture-aware systematic sigma defaults ON (1.0) for the rot3d combine - it down-weights the
    // over-extrapolated under-captured fulls and, with the mosaicity fix, lifts rotation ISa/anomalous
    // substantially. Off for non-rot3d (no combine). An explicit --capture-uncertainty always wins.
    scaling_settings.CaptureUncertaintyCoeff(capture_uncertainty_arg.value_or(scaling_settings.GetCaptureUncertaintyCoeff()));
    scaling_settings.ForcedMosaicity(forced_mosaicity_arg);
    scaling_settings.MinCCForImage(min_image_cc / 100.0);   // --min-image-cc is in percent; the setting is a fraction
    // Rotation default: run the de-novo space-group search a second time on a merge of only the
    // well-measured observations and keep whichever found more symmetry. It cannot lose symmetry - see
    // Rugnux.cpp - so the cut being imperfect only means the second opinion contributes nothing.
    scaling_settings.SearchMinZeta(search_min_zeta_arg.value_or(scaling_settings.GetSearchMinZeta()));
    scaling_settings.OutlierRejectNsigma(
        outlier_reject_nsigma.value_or(scaling_settings.GetOutlierRejectNsigma()));

    experiment.ImportScalingSettings(scaling_settings);

    // Integration radii: r1 (signal box), r2/r3 (background annulus).
    if (integration_radius_arg) {
        std::vector<float> rr;
        std::stringstream ss(*integration_radius_arg);
        std::string tok;
        while (std::getline(ss, tok, ',')) {
            trim_in_place(tok);
            if (!tok.empty())
                rr.push_back(parse_number_arg<float>(tok.c_str(), "--integration-radius", logger,
                                                     0.1f, 1000.0f));
        }
        float r1, r2, r3;
        if (rr.size() == 1) { r1 = rr[0]; r2 = r1 + 2.0f; r3 = r1 + 4.0f; }
        else if (rr.size() == 3) { r1 = rr[0]; r2 = rr[1]; r3 = rr[2]; }
        else { logger.Error("--integration-radius expects r1 or r1,r2,r3"); return 1; }
        BraggIntegrationSettings bis = experiment.GetBraggIntegrationSettings();
        bis.R1(r1).R2(r2).R3(r3);
        experiment.ImportBraggIntegrationSettings(bis);
        logger.Info("Integration radii set to r1={:.1f} r2={:.1f} r3={:.1f}", r1, r2, r3);
    } else if (!rotation_indexing) {
        // An explicit --integration-radius always wins over the stills default.
        ApplyRugnuxIntegrationRadii(experiment, rotation_indexing);
        logger.Info("Stills integration radii start at r1=6.0 r2=8.0 r3=14.0, the ring's reach measured in the pre-scan (override with --integration-radius)");
    }

    // Adaptive radii: measured in the pre-scan and applied there (Rugnux::PreScan) - on rotation the
    // signal radius from the spot width, on stills the background ring's reach from empty apertures.
    // Radii the user set by hand always win.
    const bool adaptive_integration_radius =
            !integration_radius_arg
            && adaptive_integration_radius_arg.value_or(true);

    if (forced_prediction_mosaicity_arg) {
        BraggIntegrationSettings bis = experiment.GetBraggIntegrationSettings();
        bis.ForcedPredictionMosaicity_deg(static_cast<float>(*forced_prediction_mosaicity_arg));
        experiment.ImportBraggIntegrationSettings(bis);
        logger.Info("Prediction window fixed at a rocking width of {:.4f} deg; the partiality still uses "
                    "the per-image sigma_M", *forced_prediction_mosaicity_arg);
    }

    if (integration_stencil_arg) {
        const float k = parse_number_arg<float>(integration_stencil_arg->c_str(), "--integration-stencil",
                                                logger, 0.0f, 10.0f);
        BraggIntegrationSettings bis = experiment.GetBraggIntegrationSettings();
        bis.StencilKSigma(k);
        experiment.ImportBraggIntegrationSettings(bis);
        if (!(k > 0.0f))
            logger.Info("Background ring left circular (--integration-stencil 0)");
        else
            logger.Info("Background ring elongated by {:.2f} times the beam's radial streak, per reflection", k);
    }

    if (integrator_mode) {
        BraggIntegrationSettings bis = experiment.GetBraggIntegrationSettings();
        bis.Integrator(*integrator_mode);
        experiment.ImportBraggIntegrationSettings(bis);
        logger.Info("Integrator set to {}", *integrator_mode == IntegratorMode::BoxSum ? "box-sum"
                    : *integrator_mode == IntegratorMode::ProfileGaussian ? "profile (gaussian)"
                    : "profile (empirical)");
    }

    if (integration_d_min_arg) {
        BraggIntegrationSettings bis = experiment.GetBraggIntegrationSettings();
        // 0 spells "no limit" for the sibling resolution options, so it has to mean the same here.
        bis.DMinLimit_A(*integration_d_min_arg > 0.0
                            ? std::optional<float>(static_cast<float>(*integration_d_min_arg))
                            : std::nullopt);
        experiment.ImportBraggIntegrationSettings(bis);
    }

    if (max_hkl_arg) {
        BraggIntegrationSettings bis = experiment.GetBraggIntegrationSettings();
        bis.MaxHKL(static_cast<int>(*max_hkl_arg));
        experiment.ImportBraggIntegrationSettings(bis);
        logger.Info("Predicting reflections with |h|,|k|,|l| <= {} (overriding the per-crystal bound)", *max_hkl_arg);
    }

    if (background_trim_arg) {
        BraggIntegrationSettings bis = experiment.GetBraggIntegrationSettings();
        bis.BackgroundTrimFraction(static_cast<float>(*background_trim_arg));
        experiment.ImportBraggIntegrationSettings(bis);
        logger.Info("Background ring: symmetric trimmed mean at {:.2f} instead of the default high-side clip",
                    *background_trim_arg);
    }

    if (background_clip_arg) {
        BraggIntegrationSettings bis = experiment.GetBraggIntegrationSettings();
        bis.BackgroundClipNSigma(static_cast<float>(*background_clip_arg));
        experiment.ImportBraggIntegrationSettings(bis);
        logger.Info("Background ring: high-side clip at {:.1f} sigma", *background_clip_arg);
    }

    if (overlap_arg || overlap_minpk_arg) {
        BraggIntegrationSettings bis = experiment.GetBraggIntegrationSettings();
        if (overlap_arg)
            bis.Overlap(*overlap_arg);
        if (overlap_minpk_arg)
            bis.OverlapMinPeak(static_cast<float>(*overlap_minpk_arg));
        experiment.ImportBraggIntegrationSettings(bis);
        const auto ovl = bis.GetOverlap();
        logger.Info("Overlapping signal regions: {}", ovl == OverlapMode::Reject
                    ? fmt::format("reject below {:.2f} of the profile", bis.GetOverlapMinPeak())
                    : (ovl == OverlapMode::Exclude ? std::string("exclude the shared pixels")
                                                   : std::string("off")));
    }

    // Auto (ApplyRugnuxExperimentDefaults) unless the flag says otherwise.
    {
        BraggIntegrationSettings bis = experiment.GetBraggIntegrationSettings();
        bis.BackgroundRadialCorrection(background_radial_arg);
        experiment.ImportBraggIntegrationSettings(bis);
    }

    if (flight_path) {
        BraggIntegrationSettings bis = experiment.GetBraggIntegrationSettings();
        bis.FlightPath(flight_path.value());
        experiment.ImportBraggIntegrationSettings(bis);
    }
    // Say what was assumed whether or not the flag was given. Nothing in any file states the medium,
    // so this is the only record that the run made a choice at all - and what the choice is worth
    // runs from 0.2% to 30% at the same incidence angle over this corpus.
    {
        const auto &fp_geom = experiment.GetDiffractionGeometry();
        const auto medium = experiment.GetBraggIntegrationSettings().GetFlightPath();
        const auto fp = sensor_absorption::FlightPathAttenuation::Build(
                medium, fp_geom.GetDetectorDistance_mm(), fp_geom.GetWavelength_A());
        logger.Info("Flight path: {} assumed, {:.4f} attenuation lengths over {:.0f} mm "
                    "({:+.1f}% at 45 deg to the detector normal). No file states the medium; "
                    "--flight-path air|helium|vacuum",
                    medium == FlightPathMedium::Air ? "air"
                        : (medium == FlightPathMedium::Helium ? "helium" : "vacuum"),
                    fp.d_over_L, fp_geom.GetDetectorDistance_mm(),
                    100.0 * (fp.Factor(0.7071068f) - 1.0f));
    }
    // Say what was decided whether or not the flag was given. In auto the correction is applied per
    // image from that image's ice score, so a log that only spoke when asked left no record of whether
    // it ran - and a run whose numbers differ from another's gave no way to see why.
    {
        const auto radial = experiment.GetBraggIntegrationSettings().GetBackgroundRadialCorrection();
        logger.Info("Background ring: radial curvature correction {}",
                    radial.has_value() ? (*radial ? "on" : "off")
                                       : rotation_indexing
                                             ? "auto (decided in the pre-scan on empty apertures; otherwise per image, where the ice score sees a smooth ring)"
                                             : "auto (decided in the pre-scan on empty apertures; the curve from the whole frame)");
    }

    // Detection defaults differ by workflow (RugnuxDefaultSpotFinding); each flag always wins.
    SpotFindingSettings spot_settings = RugnuxDefaultSpotFinding(rotation_indexing);
    spot_settings.signal_to_noise_threshold = sigma_spot_finding;
    spot_settings.photon_count_threshold = photon_count_threshold_spot_finding;
    if (min_pix_per_spot.has_value())
        spot_settings.min_pix_per_spot = min_pix_per_spot;
    if (adaptive_spots.has_value())
        spot_settings.adaptive_threshold = *adaptive_spots;
    spot_settings.high_resolution_limit = d_min_spot_finding;
    spot_settings.false_pixels_per_frame = false_pixels_per_frame;
    spot_settings.low_resolution_limit = d_max_spot_finding;
    ApplyRugnuxPixelGain(experiment, spot_settings, adu_per_photon);

    // Validate the assembled spot-finding settings the same way the online receivers do (broker and
    // receiver call this same function). It enforces the cross-field constraints that per-argument
    // bounds cannot express - in particular that the low-resolution limit is coarser than the
    // high-resolution limit, so --spot-low-resolution below the high-res cut no longer silently
    // rejects every pixel.
    try {
        DiffractionExperiment::CheckDataProcessingSettings(spot_settings);
    } catch (const std::exception &e) {
        logger.Error("Invalid spot-finding settings: {}", e.what());
        return 1;
    }

    // Run the shared full-analysis workflow (rotation indexing + scaling/merging live in
    // Rugnux; the experiment above carries all algorithm settings).
    config.mode = ProcessMode::FullAnalysis;
    config.provenance = output_provenance;
    if (split) {
        std::vector<int64_t> first = {0};
        // The XFEL and XTC readers read all the files as one dataset; they, too, know where each file starts.
        for (size_t k = 1; k < input_files.size(); k++)
            if (multi_reader)
                first.push_back(multi_reader->FirstImage(k));
            else if (reader_ptr == &xfel_reader)
                first.push_back(xfel_reader.FirstImage(k));
            else if (reader_ptr == &xtc_reader)
                first.push_back(xtc_reader.FirstImage(k));
        AssignSplitGroups(first, static_cast<int64_t>(reader_ptr->GetNumberOfImages()), {dataset.get()});
        config.image_group = image_groups.group;
        config.group_names = image_groups.names;
        config.reference_group = image_groups.reference;
    }
    config.start_image = start_image;
    config.end_image = end_image;
    config.stride = image_stride;
    config.nthreads = nthreads;
    config.nthreads_auto = nthreads_auto;
    config.gpu_workers_per_card = gpu_workers_per_card;
    config.gpu_home_card = gpu_home_card;
    config.host_memory_budget_bytes = host_memory_budget_bytes;
    config.spot_finding = spot_settings;
    config.rotation_indexing = rotation_indexing;
    config.detect_beam_stop = detect_beam_stop;
    config.mask_beam_stop = mask_beam_stop;
    config.beam_center_check = beam_center_check;
    config.detector_distance_given = detector_distance_mm.has_value();
    config.detector_distance_unknown = detector_distance_unknown;
    config.inactive_pixels = std::move(inactive_pixels);
    config.detector_tilt_given = rot1_rad.has_value() || rot2_rad.has_value();
    config.calibration_refine_tilt = calibration_refine_tilt;
    config.detect_saturation = !saturation_value
                               && (input_is_cbf || input_is_marccd || input_is_smv || input_is_sfrm || input_is_crystfel
                                   || input_is_panel_table || input_is_cxi || input_is_xtc);
    config.adaptive_integration_radius = adaptive_integration_radius;
    config.rotation_postrefine_geometry = rotation_postrefine_geometry;
    // Measure the spot budget from the data unless the user pinned it.
    config.measure_spot_budget = !max_spot_count_override.has_value();
    config.rotation_scale = rotation_scale;
    config.rotation_axis_given = rotation_axis.has_value();
    config.oscillation_given = oscillation_deg.has_value();
    config.file_oscillation_deg = file_oscillation_deg;
    config.rotation_indexing_image_count = rotation_indexing_image_count;
    config.prepass_fraction = prepass_fraction;
    config.forced_rotation_lattice = forced_rotation_lattice;
    config.refine_geometry = refine_geometry;
    config.refine_modules = refine_modules;
    config.force_modules = force_modules;
    config.module_diagnostics = module_diagnostics;
    config.run_scaling = run_scaling;
    config.scaling_iter = scaling_iter;
    config.reference_data = reference_data;
    config.reference_has_free_flags = reference_has_free_flags;
    config.free_flags = std::move(free_flags_data);
    config.free_flags_path = free_flags_file;
    config.reference_cell = reference_cell;
    if (reference_space_group != nullptr)
        config.reference_space_group = *reference_space_group;
    if (!dump_observations.empty())
        config.observation_dump = [path = dump_observations](const std::string &text) {
            std::ofstream(path) << text;
        };
    config.export_unmerged = RugnuxExportUnmerged(export_unmerged, true);
    config.export_unmerged_stills = RugnuxExportUnmerged(export_unmerged, false);
    if (!output_prefix.empty())
        config.unmerged_stream = [prefix = output_prefix](const std::string &suffix) -> std::unique_ptr<std::ostream> {
            const std::string path = prefix + suffix;
            auto out = std::make_unique<std::ofstream>(path, std::ios::binary | std::ios::trunc);
            if (!*out)
                throw std::runtime_error("cannot write " + path);
            return out;
        };
    config.export_observations = export_observations;
    if (stills_window_sigmas_arg)
        config.stills_window_sigmas = *stills_window_sigmas_arg;
    config.export_unmerged_partials = export_unmerged_partials;
    config.model = model;
    config.force_mr = !mr_model.empty();
    config.refine = refine_model;   // a placed model is refined unless --no-refine
    config.refine_solvent = refine_solvent;
    config.restraints = restraints;
    // When merging, the merged reflections (.mtz/.cif) are the wanted output; skip the large
    // _process.h5 unless explicitly requested. Without merging, the _process.h5 is the only output.
    // A run from frames already integrated (--mode scale) has no per-image analysis to write.
    if (!output_prefix.empty() && !integrated_request && (run_scaling ? write_process_h5_flag : true))
        config.image_sink = &sink.emplace(output_prefix);
    config.finalist_ledger = finalist_ledger_flag;
    config.live = simulate_live;
    config.fast_live = fast_live && config.live;
    if (simulate_live)
        logger.Info("Simulated live collection: image i readable (i+1) x {:.1f} ms after the run starts",
                    simulated_frame_time.count() / 1000.0);
    // As the broker does when a model is uploaded, before the collection it is for starts.
    if (simulate_live && model)
        WarmUpModelValidation(model, static_cast<size_t>(config.nthreads), logger);
    simulated_start = std::chrono::steady_clock::now();

    return RUGNUX_CONTINUE;
}

int RugnuxInputRun::RunPreparedInput() {
    JFJochReader &reader = *reader_ptr;
    Rugnux process(reader, experiment, *dataset->pixel_mask, config);

    const ActiveProcess active(process);
    std::signal(SIGINT, handle_sigint);

    ProcessResult result;
    try {
        result = integrated_request ? process.RunIntegrated(std::move(integrated_request->outcomes),
                                                            integrated_request->lattice, integrated_request->lattice_type,
                                                            std::move(integrated_request->ice), console.get())
                                    : process.Run(console.get());
    } catch (const NoLatticeFound &e) {
        // No crystal in these frames is a result, and the report says so - VERDICT= FAILED with
        // NO_LATTICE - before the run exits as failed.
        logger.Error("No crystal lattice found: {}", e.reason);
        ProcessResult failed;
        failed.warnings.push_back({PathologyCode::NO_LATTICE, "No crystal lattice was found: " + e.reason});
        failed.powder = process.GetPowderRings();
        failed.used_beam_x_pxl = experiment.GetBeamX_pxl();
        failed.used_beam_y_pxl = experiment.GetBeamY_pxl();
        failed.used_distance_mm = experiment.GetDetectorDistance_mm();
        const auto direct = experiment.GetDiffractionGeometry().GetDirectBeam_pxl();
        failed.used_direct_beam_x_pxl = direct.first;
        failed.used_direct_beam_y_pxl = direct.second;
        provenance.wall_time_s = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - invocation_start).count();
        sink.reset();   // exit() runs no destructor: the _process.h5 is closed here
        // The per-image analysis of every frame (NoLatticeFound::per_image), where a run that indexed
        // nothing puts it: the _process.h5 and the per-image table.
        if (e.per_image && !output_prefix.empty()) {
            try {
                WriteRugnuxOutputs(*e.per_image, output_prefix, output_provenance,
                                   static_cast<size_t>(std::max(1, nthreads)), logger);
            } catch (const std::exception &w) {
                logger.Error("Writing the per-image analysis failed: {}", FailureText(w));
            }
        }
        const ReportDocument doc = WriteResultReport(output_prefix, input_file, experiment, failed, logger,
                                                     provenance);
        console->Fail();
        PrintSummary(*console, doc, output_prefix, files_since, provenance.wall_time_s);
        throw RugnuxInputFailed{EXIT_FAILURE};
    } catch (const JFJochException &e) {
        // A sweep of a joint run that ends without a merge (its lattice merged nothing, say) is left out of
        // the joint merge, which goes on: the run reports it there, as a refusal of that sweep.
        if (sweep_member)
            logger.Warning("This sweep stops here and is left out of the joint merge: {}", FailureText(e));
        else
            logger.Error("Processing failed: {}", FailureText(e));
        sink.reset();
        throw RugnuxInputFailed{EXIT_FAILURE};
    } catch (const std::exception &e) {
        logger.Error("Processing failed: {}", FailureText(e));
        sink.reset();
        throw RugnuxInputFailed{EXIT_FAILURE};
    }
    if (integrated_finish)
        integrated_finish(result);
    // The axis given with --rotation-axis is where the run started; the frames refine it, and where they move it
    // far the user should know.
    if (const auto g = experiment.GetGoniometer(); config.rotation_axis_given && g && result.used_rotation_axis) {
        const Coord given = g->GetAxis(), used = result.used_rotation_axis->Normalize();
        const float angle = angle_deg(given, used);
        if (angle > 1.0f)
            logger.Warning("Rotation axis: the frames refine it to {:.4f},{:.4f},{:.4f}, {:.1f} deg from the "
                           "{:.4f},{:.4f},{:.4f} given with --rotation-axis", used.x + 0.0f, used.y + 0.0f,
                           used.z + 0.0f, angle, given.x + 0.0f, given.y + 0.0f, given.z + 0.0f);
    }
    if (sweep_member) {
        member_result = std::move(result);
        return EXIT_SUCCESS;
    }

    // Where the modules are, for a later run's --module-geometry (and any NXmx reader).
    if (!output_prefix.empty() && result.modules_placed) {
        try {
            WriteModuleGeometryFile(output_prefix + "_modules.h5", result.modules, experiment.GetDiffractionGeometry());
        } catch (const std::exception &e) {
            logger.Warning("Cannot write {}_modules.h5: {}", output_prefix, e.what());
        }
    }
    // The same, for --module-placement and the broker's /start: on stills of a detector of several modules
    // whenever placement was not turned off, also where every module was held - as given is a placement too.
    if (!output_prefix.empty() && refine_modules && result.modules.size() >= 2
        && (force_still || !RugnuxRotationData(experiment))) {
        try {
            WriteModulePlacementFile(output_prefix + "_module_placement.json", result.modules);
        } catch (const std::exception &e) {
            logger.Warning("Cannot write {}_module_placement.json: {}", output_prefix, e.what());
        }
    }

    // Per input of a run read from several, so a collection that indexed worse than the others shows - in the
    // report, and in the log below.
    if (multi_reader) {
        const auto &indexed = result.image_indexed;
        for (size_t k = 0; k < multi_reader->GetNumberOfInputs(); k++) {
            const int64_t first = multi_reader->FirstImage(k);
            const int64_t last = first + static_cast<int64_t>(multi_reader->ImagesInInput(k));
            DatasetInputCount count{.file = std::filesystem::absolute(input_files[k]).lexically_normal().string()};
            for (size_t o = 0; o < indexed.size(); o++) {
                const int64_t image = start_image + static_cast<int64_t>(o) * image_stride;
                if (image >= first && image < last) {
                    count.images++;
                    count.indexed += indexed[o] > 0.0f;
                }
            }
            result.dataset_inputs.push_back(std::move(count));
        }
    }

    // The table names its inputs; a joint merge's names its sweeps (integrated_finish). A run read from several
    // has each row in its own input's numbering.
    if (result.outputs && result.outputs->plot) {
        PerImagePlot &plot = *result.outputs->plot;
        if (multi_reader) {
            for (const DatasetInputCount &in : result.dataset_inputs)
                plot.dataset_files.push_back(in.file);
            for (size_t i = 0; i < plot.image_count; i++) {
                size_t k = multi_reader->GetNumberOfInputs() - 1;
                while (plot.image[i] < multi_reader->FirstImage(k))
                    k--;
                plot.dataset[i] = static_cast<int>(k) + 1;
                plot.image[i] -= multi_reader->FirstImage(k);
            }
        } else if (plot.dataset_files.empty())
            plot.dataset_files = {std::filesystem::absolute(input_file).lexically_normal().string()};
    }

    // Every file the run made, from what it returned.
    if (!output_prefix.empty()) {
        try {
            WriteRugnuxOutputs(result, output_prefix, output_provenance, static_cast<size_t>(std::max(1, nthreads)),
                               logger);
        } catch (const std::exception &e) {
            logger.Error("Processing failed: {}", FailureText(e));
            throw RugnuxInputFailed{EXIT_FAILURE};
        }
    }

    // The results report, next to the .mtz/.cif/.hkl. Written on every run with an output prefix -
    // including --no-merge, which still determined an indexing and geometry result worth recording.
    // The wall time is the whole invocation, which is more than result.total_time_s: that one starts
    // inside Rugnux::Run, so it counts neither opening the file nor setting up the analysis.
    provenance.wall_time_s = std::chrono::duration<double>(
            std::chrono::steady_clock::now() - invocation_start).count();
    TimingMark report_mark(logger, "results report");
    const ReportDocument doc = WriteResultReport(output_prefix, input_file, experiment, result, logger, provenance);
    report_mark.Stop();

    // The space-group search is rendered here (not in the library) so the viewer does not emit it and
    // the CLI owns the format. The report carries it too, in its developer rendering.
    if (result.space_group_search.has_value())
        logger.Info("Space-group search:\n{}", SearchSpaceGroupResultToText(*result.space_group_search));

    if (!result.merge_statistics_text.empty())
        logger.Info("Merging statistics:\n{}", result.merge_statistics_text);

    // Report statistics. The time is the whole run - a rotation two-pass integrates everything twice,
    // and the pre-scan runs before either pass, so the per-pass number understated it by 3-4x. The rate
    // and throughput stay per-pass: they say how fast rugnux moves through images, which running a
    // second pass does not change.
    logger.Info("Processing time: {:.2f} s", result.total_time_s);
    logger.Info("Total wall time: {:.2f} s", provenance.wall_time_s);
    if (result.pass_count > 1)
        logger.Info("  last pass:     {:.2f} s (of {} passes)",
                                 result.processing_time_s, result.pass_count);
    logger.Info("Frame rate:      {:.2f} Hz", result.frame_rate_hz);
    logger.Info("Total throughput:{:.2f} MB/s", result.throughput_MBs);
    // The spindle the data refined to against the one the file states (composed through the axes that carry it):
    // far apart, the file's goniometer description is worth checking. The run used the data's.
    if (const auto g = experiment.GetGoniometer(); g && g->IsScanning() && result.used_rotation_axis) {
        const Coord stated = g->GetAxis().Normalize(), refined = result.used_rotation_axis->Normalize();
        const double angle_deg = std::acos(std::min(1.0, std::fabs(static_cast<double>(stated * refined)))) * 180.0 / PI;
        if (angle_deg > 2.0)
            logger.Warning("The rotation axis refined to ({:.4f}, {:.4f}, {:.4f}), {:.1f} deg from the one the file "
                           "states ({:.4f}, {:.4f}, {:.4f}); the run used the refined axis - the file's goniometer "
                           "description may be worth checking", refined.x, refined.y, refined.z, angle_deg,
                           stated.x, stated.y, stated.z);
    }
    if (result.indexing_rate.has_value())
        logger.Info("Indexing rate:   {:.2f}%", result.indexing_rate.value() * 100.0);
    if (result.images_indexed)
        logger.Info("Images:          {} processed, {} indexed ({} lattices), {} integrated{}", result.images_processed,
                    *result.images_indexed, result.lattices_indexed.value_or(0), result.images_integrated.value_or(0),
                    result.has_merge_statistics
                    ? fmt::format(", {} merged", std::ranges::count(result.merge_statistics.image_merged, uint8_t{1}))
                    : std::string());
    if (result.images_missing > 0 || result.images_unreadable > 0)
        logger.Warning("Images skipped: {} missing (no frame there), {} unreadable", result.images_missing,
                       result.images_unreadable);
    for (size_t k = 0; k < result.dataset_inputs.size(); k++) {
        const DatasetInputCount &in = result.dataset_inputs[k];
        logger.Info("  input {}:       {:.2f}% of {} images ({})", k + 1,
                    in.images > 0 ? 100.0 * static_cast<double>(in.indexed) / static_cast<double>(in.images) : 0.0,
                    in.images, input_files[k]);
    }
    // Final one-line summary of the adopted crystal (whether de-novo determined or fixed with -S),
    // so it is not buried in the space-group-search block (which is de-novo only) or only in the mmCIF.
    // Only when something actually indexed: with a zero indexing rate the cell is whatever the lattice
    // search happened to return and no reflection was measured on it, so printing it as the run's answer
    // states a result the data do not support.
    // A rotation run can index the sweep as a whole with no frame indexing on its own.
    const bool anything_indexed = result.indexing_rate.value_or(0.0f) > 0.0f || result.rotation_lattice_found;
    if (result.space_group.has_value() && anything_indexed) {
        std::string line = fmt::format("Space group:     {} (No. {})", result.space_group->short_name(),
                                       result.space_group->number);
        // Name every group the data cannot separate, not just the representative. Some pairs share
        // their whole absence pattern - an enantiomorphic pair (P4_1 vs P4_3), or I23 vs I2_13 and
        // I222 vs I2_12_12_1, where the screw condition h00: h=2n is already implied by the
        // I-centering - so the choice among them is a convention, not a measurement. The search
        // reports the representative as the lowest space-group number; saying so here keeps the
        // summary from claiming a decision the diffraction did not make.
        // Not the adopted group itself: where --model has taken the enantiomorph, the group now
        // reported is the one the search listed as the alternative, and naming it as its own
        // alternative would read as a decision that was not made.
        bool named_alternative = false;
        if (result.space_group_search.has_value())
            for (const auto &alt : result.space_group_search->alternatives)
                if (alt.number != result.space_group->number) {
                    line += fmt::format(" or {} (No. {})", alt.short_name(), alt.number);
                    named_alternative = true;
                }
        if (named_alternative)
            line += " - indistinguishable from these data";
        logger.Info("{}", line);
    }
    if (result.consensus_cell.has_value() && anything_indexed) {
        const auto &c = result.consensus_cell.value();
        logger.Info("Unit cell:       a={:.2f} b={:.2f} c={:.2f} alpha={:.2f} beta={:.2f} gamma={:.2f}",
                                 c.a, c.b, c.c, c.alpha, c.beta, c.gamma);
    }
    if (result.indexing_rate.has_value() && !anything_indexed)
        logger.Info("No image indexed - no crystal lattice was determined from this dataset");

    // Each stage timer measures wall time inside one worker, so it counts the time that worker spent
    // BLOCKED on a contended resource - above all the GPU - as well as its own work. Dividing that by
    // the worker count, as this used to, assumes every worker was busy for the whole loop; the loop
    // in fact runs at a fraction of the workers it was given (a third of them on a large detector,
    // less on a small one), so the printed cost came out low by that same factor.
    //
    // Report the share instead. A stage's fraction of a worker's own per-image time is what that
    // stage is responsible for, whatever the contention was, and spending it against the loop's wall
    // time per image gives a number that is attributable and that sums to the loop. The worker mean
    // itself is printed at the end, because the gap between it and the wall is the waiting, and that
    // is worth seeing rather than dividing away.
    const auto &t = result.mean_processing_time;
    const double loop_ms = (result.images_processed > 0 && result.image_loop_time_s > 0.0)
            ? result.image_loop_time_s * 1e3 / static_cast<double>(result.images_processed) : 0.0;
    const double worker_mean_ms = std::isfinite(t.processing) ? t.processing * 1e3 : 0.0;
    auto stage = [&](const char *name, float mean_s) {
        // A stage that never ran has no mean at all - the per-image indexing and scaling timers are
        // never fed on the two-pass rotation path, where the lattice is forced and the merge happens
        // outside the image loop. Say nothing rather than printing nan.
        return (std::isfinite(mean_s) && worker_mean_ms > 0.0)
               ? fmt::format(" {} {:.2f}", name, mean_s * 1e3 / worker_mean_ms * loop_ms) : std::string();
    };
    logger.Info("Per-image cost (ms of loop wall, {} workers):{}{}{}{}{}{}{}{}{}{}{}   [{:.1f} ms inside a worker; "
                "the difference is waiting]",
                result.image_loop_threads > 0 ? result.image_loop_threads : nthreads,
                stage("decompress", t.compression), stage("preprocess", t.preprocessing),
                stage("azint", t.azint), stage("spot-finding", t.spot_finding),
                stage("indexing", t.indexing), stage("refinement", t.refinement),
                stage("indexing-analysis", t.indexing_analysis), stage("prediction", t.bragg_prediction),
                stage("integration", t.integration), stage("scaling", t.image_scale),
                stage("total", t.processing), worker_mean_ms);

    // The stage timers only cover the per-image loop. On a rotation run the first-pass indexing and the
    // scaling/merging sit outside it and can be a large share of the run, so report the loop against the
    // whole run instead of leaving the difference unexplained. Both are the last pass only: a two-pass
    // rotation run does all of this twice.
    if (result.images_processed > 0 && result.image_loop_time_s > 0.0) {
        const double loop_ms = result.image_loop_time_s * 1e3 / static_cast<double>(result.images_processed);
        const double outside_s = result.processing_time_s - result.image_loop_time_s;
        logger.Info("Per-image wall:  {:.2f} ms in the image loop ({:.2f} s); "
                                 "{:.2f} s outside it (first-pass indexing, scaling/merging) [last pass]",
                                 loop_ms, result.image_loop_time_s, std::max(0.0, outside_s));
    }

    if (result.cancelled)
        logger.Warning("Processing was cancelled after {} images", result.images_processed);

    console->Finish();
    PrintSummary(*console, doc, output_prefix, files_since, provenance.wall_time_s);
    return result.cancelled ? EXIT_INTERRUPTED : EXIT_SUCCESS;
}

// An input's dataset as a stills run reads it: a sweep of frame files in file order, whatever angles it states.
static std::shared_ptr<const JFJochReaderDataset> ReadStillsDataset(const std::string &f) {
    const auto read = [&f](auto reader) {
        reader.ReadFiles(f, true);
        return reader.GetDataset();
    };
    if (JFJochCBFReader::CanRead(f))
        return read(JFJochCBFReader());
    if (JFJochMarCCDReader::CanRead(f))
        return read(JFJochMarCCDReader());
    if (JFJochSMVReader::CanRead(f))
        return read(JFJochSMVReader());
    if (JFJochSFRMReader::CanRead(f))
        return read(JFJochSFRMReader());
    JFJochHDF5Reader r;
    r.ReadFile(f);
    return r.GetDataset();
}

int RugnuxCli::Run() {
    // The sweeps the inputs are (RugnuxSweeps.h). One input, a stills run and anything the readers refuse
    // are read as they were.
    const auto describe_file = [this](const std::string &f) {
        RugnuxInputDescription d;
        if (!crystfel_geometry.empty())
            d.foreign = true;
        else if (JFJochCBFReader::CanRead(f) || JFJochMarCCDReader::CanRead(f) || JFJochSMVReader::CanRead(f)
                 || JFJochSFRMReader::CanRead(f))
            d.frame_template = RugnuxFrameTemplate(f);
        else
            d.foreign = JFJochXFELReader::CanReadPanelTable(f) || JFJochXFELReader::CanReadCXI(f)
                        || JFJochXTCReader::CanRead(f);
        return d;
    };
    // -s / -e lists give each rotation sweep its own range: a scale or a stills run has no sweeps to give them to.
    if ((mode == RugnuxMode::Scale || force_still) && (!sweep_start_image.empty() || !sweep_end_image.empty())) {
        logger.Error("-s / -e take a list (one value per sweep) only with several rotation sweeps, not with {}",
                     mode == RugnuxMode::Scale ? "--mode scale" : "--force-still");
        return EXIT_FAILURE;
    }
    // --mode scale: several _process.h5 files are one stills merge, checked where they are read.
    if (mode == RugnuxMode::Scale) {
        try {
            return RugnuxInputRun(*this).Process();
        } catch (const RugnuxInputFailed &f) {
            return f.code;
        }
    }
    // --force-still: every input is stills, so several inputs are one stills run - rotation masters, and
    // sweeps of frame files, each named by one of its frames, in the order given.
    if (force_still) {
        std::vector<std::string> inputs;
        std::set<std::string> templates;
        for (const auto &f: input_files)
            if (const std::string t = describe_file(f).frame_template; t.empty() || templates.insert(t).second)
                inputs.push_back(f);
        input_files = inputs;
        // Inputs at different geometries - detector distance, beam centre, wavelength - are not one stills run,
        // which refines one geometry for all its frames: each setup is processed on its own, with its own
        // geometry, into <prefix>_g<k>_process.h5, and the frames of all of them are scaled and merged together
        // as --mode scale merges several stills runs. The files of a split description are always one stills run:
        // its groups are numbered over the whole run.
        std::vector<std::vector<std::string>> groups;
        if (mode == RugnuxMode::MX && !split && input_files.size() > 1 && crystfel_geometry.empty()
            && std::none_of(input_files.begin(), input_files.end(), [&](const std::string &f) {
                    return describe_file(f).foreign; })) {
            std::vector<DiffractionExperiment> setups;
            for (const auto &f: input_files) {
                try {
                    setups.push_back(ReadStillsDataset(f)->experiment);
                } catch (const std::exception &e) {
                    logger.Error("{} cannot be read: {}", f, e.what());
                    return EXIT_FAILURE;
                }
            }
            for (const auto &g: GroupStillsBySetup(setups)) {
                groups.emplace_back();
                for (size_t i: g)
                    groups.back().push_back(input_files[i]);
            }
        }
        if (groups.size() < 2) {
            try {
                return RugnuxInputRun(*this).Process();
            } catch (const RugnuxInputFailed &f) {
                return f.code;
            }
        }
        if (output_prefix.empty()) {
            logger.Error("Stills at {} different geometries are processed one geometry at a time and merged from "
                         "their _process.h5 files: give an output prefix with -o", groups.size());
            return EXIT_FAILURE;
        }
        std::vector<std::string> processed;
        for (size_t k = 0; k < groups.size(); k++) {
            RugnuxInputRun g(*this);
            g.input_files = groups[k];
            g.output_prefix = output_prefix + "_g" + std::to_string(k + 1);
            g.run_scaling = false;
            if (k > 0)
                g.invocation_start = std::chrono::steady_clock::now();
            logger.Info("Geometry {} of {}: {} input(s), from {}, into {}_*", k + 1, groups.size(), groups[k].size(),
                        groups[k].front(), g.output_prefix);
            int rc;
            try {
                rc = g.Process();
            } catch (const RugnuxInputFailed &f) {
                rc = f.code;
            }
            if (g.log_file_sink)
                log_sinks->remove_sink(g.log_file_sink);
            if (rc != EXIT_SUCCESS) {
                logger.Error("Geometry {} ({}) failed", k + 1, groups[k].front());
                return rc;
            }
            processed.push_back(g.output_prefix + "_process.h5");
        }
        RugnuxInputRun merge(*this);
        merge.mode = RugnuxMode::Scale;
        merge.input_files = processed;
        merge.invocation_start = std::chrono::steady_clock::now();
        try {
            return merge.Process();
        } catch (const RugnuxInputFailed &f) {
            return f.code;
        }
    }
    // What a sweep is read as, for its rotation, wavelength and frames: the reader the run itself would take.
    // A master holding several scans is one sweep per scan (the part of each within -s / -e), in --mode mx and where
    // no -s / -e list gives the sweeps' frames already.
    const bool split_scans = mode == RugnuxMode::MX && sweep_start_image.empty() && sweep_end_image.empty();
    const auto describe_sweep = [&](const std::string &f) {
        const auto describe = [&](const JFJochReader &r) {
            RugnuxInputDescription d;
            if (const auto dataset = r.GetDataset()) {
                // --oscillation / --rotation-axis as the run applies them; where they do not make the input a
                // sweep, the run says so
                auto g = dataset->experiment.GetGoniometer();
                try {
                    g = RugnuxUserGoniometer(g, oscillation_deg, rotation_axis);
                } catch (const std::invalid_argument &) {}
                d.rotation = g.has_value() && g->GetIncrement_deg() != 0.0f;
                d.increment_deg = g ? std::fabs(g->GetIncrement_deg()) : 0.0;
                d.wavelength_A = dataset->experiment.GetWavelength_A();
                d.images = static_cast<int64_t>(r.GetNumberOfImages());
                for (const auto &scan: split_scans ? dataset->scans : std::vector<JFJochReaderScan>{}) {
                    const int64_t first = std::max<int64_t>(scan.first_image, start_image);
                    const int64_t end = std::min<int64_t>(scan.first_image + scan.images,
                                                          end_image < 0 ? d.images : end_image);
                    if (end > first)
                        d.scans.emplace_back(first, end);
                }
                if (d.scans.size() < 2)
                    d.scans.clear();
            }
            return d;
        };
        if (JFJochCBFReader::CanRead(f)) {
            JFJochCBFReader r;
            r.ReadFiles(f);
            return describe(r);
        }
        if (JFJochMarCCDReader::CanRead(f)) {
            JFJochMarCCDReader r;
            r.ReadFiles(f);
            return describe(r);
        }
        if (JFJochSMVReader::CanRead(f)) {
            JFJochSMVReader r;
            r.ReadFiles(f);
            return describe(r);
        }
        if (JFJochSFRMReader::CanRead(f)) {
            JFJochSFRMReader r;
            r.ReadFiles(f);
            return describe(r);
        }
        JFJochHDF5Reader r;
        r.ReadFile(f);
        return describe(r);
    };
    // The inputs are read side by side: frame files need no lock, and HDF5 masters take turns on theirs.
    // A failure is reported for the first input that fails, as when they were read one after another.
    const auto describe_sweeps = [&](const std::vector<std::string> &fs) {
        std::vector<RugnuxInputDescription> d(fs.size());
        std::vector<std::string> error(fs.size());
        ParallelFor(static_cast<int>(fs.size()), nthreads > 0 ? nthreads : AvailableCpus(), [&](int i) {
            try {
                d[i] = describe_sweep(fs[i]);
            } catch (const std::exception &e) {
                error[i] = fmt::format("{} cannot be read: {}", fs[i], e.what());
            }
        });
        for (const auto &e: error)
            if (!e.empty())
                throw std::runtime_error(e);
        return d;
    };
    // One input is asked only whether it is a master of several scans; one that cannot say is read as before, which
    // reports what is wrong with it.
    RugnuxSweepPlan plan;
    if (input_files.size() > 1 || split_scans) {
        try {
            plan = PlanRugnuxSweeps(input_files, describe_file, describe_sweeps);
        } catch (const std::exception &e) {
            if (input_files.size() > 1) {
                logger.Error("{}", e.what());
                return EXIT_FAILURE;
            }
        }
    }

    if (plan.sweeps.size() < 2) {
        if (!sweep_start_image.empty() || !sweep_end_image.empty()) {
            logger.Error("-s / -e take a list (one value per sweep) only with several rotation sweeps");
            return EXIT_FAILURE;
        }
        if (sweeps_mode != RugnuxSweepsMode::Joint)
            logger.Warning("--sweeps {} needs several rotation sweeps; there is one, processed on its own",
                           sweeps_mode == RugnuxSweepsMode::All ? "all" : "separate");
        // Frames of one sweep: any of them names it.
        if (plan.sweeps.size() == 1)
            input_files = {plan.sweeps[0].input};
        try {
            return RugnuxInputRun(*this).Process();
        } catch (const RugnuxInputFailed &f) {
            return f.code;
        }
    }

    for (size_t k = 0; k < plan.sweeps.size(); k++)
        logger.Info("Sweep {}: {}", k + 1, plan.sweeps[k].label);
    // The scans of a master holding several: each sweep's frames as an -s / -e list would give them.
    if (std::any_of(plan.sweeps.begin(), plan.sweeps.end(), [](const RugnuxSweep &s) { return s.end_image >= 0; }))
        for (const auto &s: plan.sweeps) {
            sweep_start_image.push_back(static_cast<int>(s.end_image >= 0 ? s.first_image : start_image));
            sweep_end_image.push_back(static_cast<int>(s.end_image >= 0 ? s.end_image : end_image));
        }
    for (const auto &s: RugnuxSiblingSweeps(plan, {".cbf", ".img", ".mccd", ".osc", ".sfrm"}))
        logger.Info("Also beside these inputs, not given and so not processed: {}", s);
    // -s / -e: one value for every sweep, or a list with one per sweep.
    for (const auto *list : {&sweep_start_image, &sweep_end_image})
        if (!list->empty() && list->size() != plan.sweeps.size()) {
            logger.Error("-s / -e list {} values for {} sweeps: give one value, or one per sweep in the order given",
                         list->size(), plan.sweeps.size());
            return EXIT_FAILURE;
        }
    if (sweeps_mode != RugnuxSweepsMode::Separate && (write_process_h5_flag || export_unmerged_partials)) {
        // The joint merge has no frames of its own to write per image: its input is the sweeps' fulls.
        logger.Error("--write-process-h5 and --export-unmerged-partials write one sweep's frames; with several sweeps "
                     "merged jointly there are none - give --sweeps separate, or the sweeps one at a time");
        return EXIT_FAILURE;
    }
    if (sweeps_mode != RugnuxSweepsMode::Separate)
        return RunJointSweeps(plan);

    // --sweeps separate: each sweep alone, as if it had been the one input, into <prefix>_s<k>.
    int failed = 0;
    for (size_t k = 0; k < plan.sweeps.size(); k++) {
        RugnuxInputRun sweep(*this);
        sweep.input_files = {plan.sweeps[k].input};
        sweep.SweepImageRange(k);
        // Each sweep's report times that sweep; the first also the start-up before it.
        if (k > 0)
            sweep.invocation_start = std::chrono::steady_clock::now();
        if (!output_prefix.empty())
            sweep.output_prefix = output_prefix + "_s" + std::to_string(k + 1);
        logger.Info("Sweep {} of {}: {} into {}_*", k + 1, plan.sweeps.size(), plan.sweeps[k].label,
                    sweep.output_prefix);
        int rc;
        try {
            rc = sweep.Process();
        } catch (const RugnuxInputFailed &f) {
            rc = f.code;
        }
        if (sweep.log_file_sink)
            log_sinks->remove_sink(sweep.log_file_sink);
        if (rc != EXIT_SUCCESS) {
            logger.Error("Sweep {} ({}) failed", k + 1, plan.sweeps[k].label);
            failed++;
        }
    }
    if (failed > 0)
        logger.Error("{} of {} sweeps failed", failed, plan.sweeps.size());
    return failed > 0 ? EXIT_FAILURE : EXIT_SUCCESS;
}


namespace {
    // The lines a sweep run beside others logs (RugnuxCli::RunSweeps), kept to be written into the run's log
    // as one block once it ends: in an unlinked temporary file, not in memory - a run logs for as long as it
    // runs, and its own log file has every line as it comes. The file is made with the first line and closed
    // once the lines are handed on.
    class HeldLogSink : public spdlog::sinks::base_sink<std::mutex> {
    public:
        // Every line held, handed to the sinks in the order it came.
        void Replay(const std::vector<spdlog::sink_ptr> &to) {
            std::lock_guard lock(mutex_);
            if (!file)
                return;
            std::rewind(file.get());
            Record r;
            std::string name, payload;
            while (std::fread(&r, sizeof r, 1, file.get()) == 1) {
                name.resize(r.name_size);
                payload.resize(r.payload_size);
                if (std::fread(name.data(), 1, name.size(), file.get()) != name.size()
                    || std::fread(payload.data(), 1, payload.size(), file.get()) != payload.size())
                    break;
                spdlog::details::log_msg msg(spdlog::log_clock::time_point(spdlog::log_clock::duration(r.time)),
                                             {}, name, r.level, payload);
                msg.thread_id = r.thread_id;
                for (const auto &sink : to)
                    sink->log(msg);
            }
            file.reset();
        }
    protected:
        void sink_it_(const spdlog::details::log_msg &msg) override {
            if (!file) {
                file.reset(std::tmpfile());
                if (!file)
                    throw std::runtime_error("No temporary file to hold a sweep's log in");
            }
            const Record r{msg.time.time_since_epoch().count(), msg.thread_id, msg.level, msg.logger_name.size(),
                           msg.payload.size()};
            std::fwrite(&r, sizeof r, 1, file.get());
            std::fwrite(msg.logger_name.data(), 1, msg.logger_name.size(), file.get());
            std::fwrite(msg.payload.data(), 1, msg.payload.size(), file.get());
        }
        void flush_() override {}
    private:
        struct Record {
            spdlog::log_clock::duration::rep time;
            size_t thread_id;
            spdlog::level::level_enum level;
            size_t name_size, payload_size;
        };
        std::unique_ptr<std::FILE, int (*)(std::FILE *)> file{nullptr, &std::fclose};
    };

    // What fn held of each card: the memory in use before it, and the most in use while it ran - by this
    // process and any other - read every few milliseconds. Empty without a GPU.
    std::vector<CardUse> MeasureCardUse(const std::function<void()> &fn) {
        std::vector<CardUse> use(get_gpu_count());
        for (size_t d = 0; d < use.size(); d++)
            use[d].total = get_gpu_total_memory(static_cast<int32_t>(d));
        // Read on threads of their own, which go from card to card: the caller's stays on its card.
        const auto read = [&use](bool first) {
            for (size_t d = 0; d < use.size(); d++) {
                set_gpu(static_cast<int32_t>(d));
                size_t free_bytes = 0, total_bytes = 0;
                const size_t in_use = get_gpu_free_memory(free_bytes, total_bytes) ? total_bytes - free_bytes : 0;
                if (first)
                    use[d].before = in_use;
                use[d].most = std::max(use[d].most, in_use);
            }
        };
        std::thread(read, true).join();
        {
            std::jthread reader([&](std::stop_token stop) {
                while (!stop.stop_requested()) {
                    read(false);
                    std::this_thread::sleep_for(std::chrono::milliseconds(5));
                }
            });
            fn();
        }
        return use;
    }
}

// The runs of sweeps `ks` of a joint run, job(from, k) for each: `ended(k, run)` is handed each run, in the
// order of `ks` and on the calling thread, and where it returns false no more are started and those running
// are waited for. sweeps_side_by_side of them run at a time, each on a thread of its own and from a copy of the
// command line (`from`) with a console and a log of its own, which keep what it shows and logs: that is written
// out as one block before the run is handed on, so the terminal and the log read as if the runs had been made
// one after another, and each takes its share of the machine (SIDE_BY_SIDE_GPU_WORKERS, the host memory budget).
// One at a time, each runs on the calling thread from the command line itself, writing as it goes.
void RugnuxCli::RunSweeps(const std::vector<size_t> &ks, const SweepJob &job,
                          const std::function<bool(size_t k, JointMemberSweep &run)> &ended) {
    if (sweeps_side_by_side <= 1 || ks.size() < 2) {
        for (const size_t k : ks) {
            JointMemberSweep run = job(*this, k);
            if (!ended(k, run))
                return;
        }
        return;
    }
    struct Run {
        std::optional<JointMemberSweep> sweep;
        std::exception_ptr error;
        std::string console;
        std::shared_ptr<HeldLogSink> log = std::make_shared<HeldLogSink>();
        bool done = false;
    };
    std::vector<Run> runs(ks.size());
    std::mutex m;
    std::condition_variable run_done;
    std::atomic<size_t> next{0};
    std::atomic<bool> stop{false};
    // Each thread's runs have a home card of their own, thread t's card t, so that the merges of those running
    // at a time are spread over the cards as evenly as there are threads (ProcessConfig::gpu_home_card); the
    // thread itself starts on it, as what the run does on it follows its thread's card.
    const auto worker = [&](int32_t home_card) {
        if (get_gpu_count() > 0)
            set_gpu(home_card);
        for (size_t i = next++; i < ks.size() && !stop; i = next++) {
            Run &r = runs[i];   // this thread's alone until it is done
            RugnuxCli from(*this);
            from.gpu_workers_per_card = SIDE_BY_SIDE_GPU_WORKERS;
            from.gpu_home_card = home_card;
            from.host_memory_budget_bytes = HostMemoryBudget() / sweeps_side_by_side;
            from.console = std::make_shared<RugnuxConsole>(verbose, /*held=*/true);
            from.log_sinks = std::make_shared<spdlog::sinks::dist_sink_mt>();
            from.log_sinks->add_sink(r.log);
            if (!verbose)
                from.log_sinks->add_sink(MakeConsoleSink(from.console));
            Logger::RouteThread(from.log_sinks);
            from.logger = Logger("rugnux");
            try {
                r.sweep = job(from, ks[i]);
            } catch (...) {
                r.error = std::current_exception();
            }
            from.console->Finish();
            Logger::RouteThread(nullptr);
            // Nothing of the run logs into its block any more - a Logger it made may outlive it - and the
            // block is read on the calling thread.
            from.log_sinks->set_sinks({});
            r.console = from.console->TakeHeld();
            {
                std::lock_guard lock(m);
                r.done = true;
            }
            run_done.notify_all();
        }
    };
    // A run's log goes where the run's own does, but for the terminal: its warnings are in its block already.
    std::vector<spdlog::sink_ptr> log_to;
    for (const auto &sink : log_sinks->sinks())
        if (sink != g_console_sink)
            log_to.push_back(sink);
    std::exception_ptr error;
    {
        std::vector<std::jthread> threads;
        for (size_t t = 0; t < std::min<size_t>(sweeps_side_by_side, ks.size()); t++)
            threads.emplace_back(worker, RoleCard(static_cast<int32_t>(t), 0, get_gpu_count()));
        for (size_t i = 0; i < ks.size(); i++) {
            Run &r = runs[i];
            {
                std::unique_lock lock(m);
                run_done.wait(lock, [&r] { return r.done; });
            }
            console->Block(r.console);
            r.log->Replay(log_to);
            if (r.error) {
                error = r.error;
                break;
            }
            if (!ended(ks[i], *r.sweep))
                break;
        }
        stop = true;
    }
    if (error)
        std::rethrow_exception(error);
}

int RugnuxCli::RunJointSweeps(const RugnuxSweepPlan &plan) {
    // The whole run's log, from the start: each sweep writes its own beside it, and the joint merge goes on
    // in this one.
    if (!output_prefix.empty()) {
        SetLogFile(output_prefix + "_log.txt");
        try {
            auto file = std::make_shared<LogFileSink>(g_log_file);
            for (const auto &m : early_log->last_raw())
                file->log(m);
            log_sinks->add_sink(file);
            log_open = true;
        } catch (const std::exception &e) {
            logger.Warning("The log file {} cannot be written: {}", g_log_file, e.what());
            SetLogFile("");
        }
    }
    // What was logged before it, which each sweep's log starts with too: from here on, the sweeps log beside
    // one another.
    log_sinks->remove_sink(early_log);
    // The sockets the run keeps to (PrepareRugnuxInput), decided here once for the sweeps.
    if (nthreads <= 0)
        ConfineToGpuPackages(get_gpu_numa_nodes());
    // Each sweep processed on its own first, writing nothing, its fulls kept: the first level. `distance_mm`
    // replaces the file's detector distance where given, `hold_distance` keeps the run there (no geometry fit
    // moves it), and `cell` is the reference cell (-C) where given. From the command line `from` (RunSweeps).
    // `check` says whether the run makes its distance check, leaves it to this run (ProcessConfig::distance_check)
    // or is made for it alone (ProcessConfig::distance_check_only); `triclinic` makes it the triclinic lattice
    // hypothesis's alone.
    enum class DistanceCheck { Run, Left, Alone };
    // Whether a sweep's run starts with the spindle turned opposite to its file's axis: the sign its detector
    // setting's sweeps found (below), once they have run.
    std::vector<bool> start_flipped(plan.sweeps.size(), false);
    const auto run_member = [&](const RugnuxCli &from, size_t k, std::optional<float> distance_mm,
                                std::optional<UnitCell> cell, const std::string &log_suffix, bool hold_distance = false,
                                std::optional<std::array<float, 2>> held_beam = std::nullopt,
                                DistanceCheck check = DistanceCheck::Run, bool triclinic = false,
                                std::optional<std::array<float, 2>> tilt_rad = std::nullopt) {
        RugnuxInputRun sweep(from);
        sweep.input_files = {plan.sweeps[k].input};
        sweep.SweepImageRange(k);
        sweep.log_open = false;
        if (distance_mm)
            sweep.detector_distance_mm = distance_mm;
        if (held_beam) {
            sweep.beam_x = (*held_beam)[0];
            sweep.beam_y = (*held_beam)[1];
        }
        if (tilt_rad) {
            sweep.rot1_rad = (*tilt_rad)[0];
            sweep.rot2_rad = (*tilt_rad)[1];
        }
        if (cell)
            sweep.fixed_reference_unit_cell = cell;
        // A sweep of a joint run writes its log, and nothing else (sweep_member).
        if (!output_prefix.empty())
            sweep.output_prefix = output_prefix + "_s" + std::to_string(k + 1) + log_suffix;
        sweep.sweep_member = true;
        int rc;
        // The geometry its file gives, as read: what the sweeps of one detector setting share.
        std::array<double, 6> header{NAN, NAN, NAN, NAN, 0.0, 0.0};
        std::optional<DiffractionGeometry> header_geometry;
        std::optional<Coord> file_axis;
        try {
            rc = sweep.PrepareRugnuxInput();
            if (rc == RUGNUX_CONTINUE) {
                header = {sweep.experiment.GetDetectorDistance_mm(), sweep.experiment.GetBeamX_pxl(),
                          sweep.experiment.GetBeamY_pxl(), sweep.experiment.GetWavelength_A(),
                          sweep.experiment.GetPoniRot1_rad(), sweep.experiment.GetPoniRot2_rad()};
                header_geometry = sweep.experiment.GetDiffractionGeometry();
                // A file that leaves the axis open has no sense of its own to vote with (AxisHypotheses).
                const bool axis_open = sweep.dataset && (sweep.dataset->rotation_axis_unstated
                                                         || !sweep.dataset->other_turning_axes.empty());
                if (const auto gon = sweep.experiment.GetGoniometer(); gon && !axis_open) {
                    file_axis = gon->GetAxis();
                    if (start_flipped[k]) {
                        GoniometerAxis flipped = *gon;
                        flipped.Axis(-gon->GetAxis());
                        sweep.experiment.Goniometer(flipped);
                    }
                }
                sweep.config.sweep_member = true;
                sweep.config.hold_detector_distance = hold_distance;
                sweep.config.distance_check = check != DistanceCheck::Left;
                sweep.config.distance_check_only = check == DistanceCheck::Alone;
                sweep.config.triclinic_hypothesis = triclinic;
                if (held_beam) {
                    sweep.config.hold_beam_center = true;
                    sweep.config.beam_center_check = false;
                }
                sweep.config.model.reset();
                sweep.config.force_mr = false;
                sweep.config.image_sink = nullptr;
                rc = sweep.RunPreparedInput();
            }
        } catch (const RugnuxInputFailed &f) {
            rc = f.code;
        }
        if (sweep.log_file_sink)
            sweep.log_sinks->remove_sink(sweep.log_file_sink);
        JointMemberSweep m;
        m.label = plan.sweeps[k].label;
        m.header_distance_mm = header[0];
        m.header_beam_x_px = header[1];
        m.header_beam_y_px = header[2];
        m.header_wavelength_A = header[3];
        m.header_rot1_rad = header[4];
        m.header_rot2_rad = header[5];
        m.header_geometry = header_geometry;
        m.given_cell = cell;
        if (plan.sweeps[k].frames)
            std::tie(m.series, m.series_first) = SweepSeriesPlace(plan.sweeps[k].input);
        if (rc == EXIT_SUCCESS && sweep.member_result && sweep.member_result->distance_check_stood)
            m.distance_check_stood = true;
        else if (rc == EXIT_SUCCESS && sweep.member_result && sweep.member_result->outputs
                 && sweep.member_result->outputs->merged) {
            const MergedOutput &merged = *sweep.member_result->outputs->merged;
            m.n_frames = static_cast<int64_t>(sweep.member_result->images_processed);
            m.cell = merged.cell;
            m.space_group = merged.experiment.GetSpaceGroupOrP1();
            m.merged = merged.reflections;
            m.fulls = merged.scaled_fulls;
            m.batches = sweep.member_result->outputs->unmerged_batches;
            if (sweep.member_result->outputs->plot)
                m.plot = *sweep.member_result->outputs->plot;
            m.cc_half = merged.statistics.overall.cc_half;
            m.cc_anom = merged.statistics.overall.cc_anom;
            m.completeness = merged.statistics.overall.possible_unique_reflections > 0
                             ? 100.0 * merged.statistics.overall.unique_reflections
                               / merged.statistics.overall.possible_unique_reflections : NAN;
            m.d_min = merged.statistics.overall.d_min;
            // Resolved as the merge reads it (ErrorModelResolved): the bin fit's b clear of zero, or the bootstrap
            // bounding ISa from above. The bin fit alone reads the b of a sweep measured too well for it to see as it
            // reads a b that failed.
            m.isa = sweep.member_result->error_model_isa_resolved
                    || std::isfinite(sweep.member_result->error_model_isa_high)
                    ? sweep.member_result->error_model_isa : NAN;
            m.distance_mm = sweep.member_result->used_distance_mm;
            m.beam_x_px = sweep.member_result->used_direct_beam_x_pxl;
            m.beam_y_px = sweep.member_result->used_direct_beam_y_pxl;
            m.rot1_rad = sweep.member_result->used_detector_tilt_deg[0] * PI / 180.0;
            m.rot2_rad = sweep.member_result->used_detector_tilt_deg[1] * PI / 180.0;
            m.twin_overlap_index = sweep.member_result->twin_overlap_index;
            m.cell_esd = sweep.member_result->cell_esd;
            m.geometry_frames = sweep.member_result->rotation_geometry_frames;
            m.distance_check_deferred = sweep.member_result->distance_check_deferred;
            m.triclinic_hypothesis = sweep.member_result->triclinic_hypothesis;
            m.axis_flipped = file_axis && sweep.member_result->used_rotation_axis
                             && *sweep.member_result->used_rotation_axis * *file_axis < 0.0f;
            m.rocking_width_fulls = std::move(sweep.member_result->rocking_width_fulls);
            m.ice = sweep.member_result->ice_sums;
        }
        return m;
    };
    // What a sweep's run gave, said once it is in.
    const auto log_run = [&](size_t k, const JointMemberSweep &m) {
        if (!m.merged.empty())
            logger.Info("Sweep {}: {} frames, {} in {:.3f} {:.3f} {:.3f} {:.2f} {:.2f} {:.2f} at {:.2f} mm, {} fulls, "
                        "{} merged to {:.3f} A, ISa {:.1f}", k + 1, m.n_frames, m.space_group.xhm(), m.cell.a, m.cell.b,
                        m.cell.c, m.cell.alpha, m.cell.beta, m.cell.gamma, m.distance_mm, m.fulls.size(), m.merged.size(),
                        m.d_min, m.isa);
        else
            logger.Warning("Sweep {} ({}) gave no merge", k + 1, plan.sweeps[k].label);
    };
    // The joint merge's host memory budget: the run's whole budget, which its sweeps share while they run side by
    // side. Where the merge does not fit it, the run stops with what it needs: the result must not depend on the
    // machine it runs on.
    const size_t budget = HostMemoryBudget();
    const auto not_enough_memory = [&](const std::string &what, size_t need) {
        if (host_memory_budget_bytes > 0)
            logger.Error("Not enough host memory: {} about {:.1f} GB, and --host-memory gives this run {:.1f} GB",
                         what, need / 1e9, budget / 1e9);
        else
            logger.Error("Not enough host memory: {} about {:.1f} GB, and this machine has {:.1f} GB for it ({:.0f}% "
                         "of its {:.1f} GB of RAM). The data set is too large for this machine; it needs one with at "
                         "least {:.0f} GB of RAM", what, need / 1e9, budget / 1e9, 100.0 * HOST_MEMORY_BUDGET_FRACTION,
                         get_host_total_memory() / 1e9, std::ceil(need / HOST_MEMORY_BUDGET_FRACTION / 1e9));
    };
    const auto joint_merge_fits = [&](const std::vector<JointMemberSweep> &sweeps) {
        const size_t need = JointMergeHostBytes(sweeps);
        if (need <= budget)
            return true;
        not_enough_memory("the joint merge of these sweeps needs", need);
        return false;
    };
    std::vector<JointMemberSweep> members;
    std::vector<std::string> inputs;
    const auto own_run = [&](RugnuxCli &from, size_t k) {
        from.logger.Info("Sweep {} of {}: {}, processed on its own", k + 1, plan.sweeps.size(), plan.sweeps[k].label);
        return run_member(from, k, std::nullopt, std::nullopt, "", false, std::nullopt, DistanceCheck::Left);
    };
    // What the sweeps run so far hold can only grow with the ones still to run: where it already does not fit,
    // the run stops there rather than after the rest.
    const auto keep_own_run = [&](size_t k, JointMemberSweep &run) {
        log_run(k, run);
        members.push_back(std::move(run));
        inputs.push_back(plan.sweeps[k].input);
        return joint_merge_fits(members);
    };
    // The first sweeps one at a time, as each sweep took its share of the card side by side, until one has merged:
    // what its run held of the card at its most is what a sweep's run is taken to hold, and the rest run side by
    // side, as many at a time as fit the card and the CPUs together (SweepsSideBySide). Where the card is too small
    // for even one run's passes beside one another (gpu_takes_turns), and in a simulated live collection, which
    // times its frames from the one start, one at a time.
    RugnuxCli first(*this);
    first.gpu_workers_per_card = SIDE_BY_SIDE_GPU_WORKERS;
    std::vector<CardUse> cards;
    while (members.size() < plan.sweeps.size() && (members.empty() || members.back().merged.empty())) {
        const size_t k = members.size();
        JointMemberSweep run;
        cards = MeasureCardUse([&] { run = own_run(first, k); });
        if (!keep_own_run(k, run))
            return EXIT_FAILURE;
    }
    // What the joint merge will need is known, near enough, once one sweep has merged: its fulls grow with
    // the rotation the sweeps cover, so the first merged sweep's need, taken over the rotation of all of them
    // (each over its -s / -e), is what they will need together. Where that does not fit, the run stops here,
    // before the other sweeps are integrated, rather than after all of them.
    if (!members.empty() && !members.back().merged.empty()) {
        std::vector<double> arc_deg(plan.sweeps.size());
        for (size_t k = 0; k < plan.sweeps.size(); ++k) {
            const RugnuxSweep &sw = plan.sweeps[k];
            const int64_t start = sweep_start_image.empty() ? start_image : sweep_start_image[k];
            const int64_t end_given = sweep_end_image.empty() ? end_image : sweep_end_image[k];
            const int64_t end = end_given < 0 ? sw.images : std::min<int64_t>(end_given, sw.images);
            arc_deg[k] = static_cast<double>(std::max<int64_t>(end - start, 0)) * sw.increment_deg;
        }
        const size_t k = members.size() - 1;
        const size_t need = PredictedJointMergeHostBytes(members.back(), arc_deg[k],
                                                         std::accumulate(arc_deg.begin(), arc_deg.end(), 0.0));
        logger.Info("Joint merge: about {:.1f} GB of host memory predicted for all {} sweeps from sweep {}'s {} fulls "
                    "over {:.1f} deg ({:.1f} GB available)", need / 1e9, plan.sweeps.size(), k + 1,
                    members.back().fulls.size(), arc_deg[k], budget / 1e9);
        if (need > budget) {
            not_enough_memory(fmt::format("the joint merge of these sweeps will need (predicted from sweep {}, before "
                                          "the other sweeps are integrated)", k + 1), need);
            return EXIT_FAILURE;
        }
    }
    if (!(!cards.empty() && gpu_takes_turns()) && !simulate_live)
        sweeps_side_by_side = SweepsSideBySide(plan.sweeps.size() - members.size(),
                                               nthreads > 0 ? nthreads : AvailableCpus(), cards);
    size_t sweep_held = 0;   // of all the cards together
    for (const CardUse &card : cards)
        sweep_held += card.most - std::min(card.most, card.before);
    logger.Info("Sweeps side by side: {} (a sweep's run alone held {:.2f} GB of the card at its most)",
                sweeps_side_by_side, sweep_held / 1e9);
    std::vector<size_t> rest;
    for (size_t k = members.size(); k < plan.sweeps.size(); ++k)
        rest.push_back(k);
    bool fits = true;
    RunSweeps(rest, own_run, [&](size_t k, JointMemberSweep &run) { return fits = keep_own_run(k, run); });
    if (!fits)
        return EXIT_FAILURE;

    // One cell for the crystal (SharedCellTarget). A sweep that found no lattice of this crystal on its own -
    // it merged nothing, or nothing that correlates with the reference on any axes - is processed again given
    // the target sweep's cell (-C): de novo indexing of one sweep can miss a large cell that the crystal's other
    // sweeps have measured. Its join is then decided on its intensities, as every sweep's is. Only a sweep that
    // failed is given the cell: given to every sweep from the start, it moved sweeps that index well de novo
    // into another setting or centring. Where -C was given, every sweep already had a cell. A sweep of a
    // detector setting that is processed again at the setting's distance below is given the cell in that run.
    // How the sweeps relate to the reference sweep, and which join the merge.
    const auto relate = [&](const std::vector<MergedReflection> *placed_merge = nullptr,
                            const gemmi::SpaceGroup *group = nullptr) {
        JointSweepRelation r = RelateJointSweeps(members, placed_merge, group);
        if (sweeps_mode == RugnuxSweepsMode::All)
            KeepEverySweep(r);
        return r;
    };
    JointSweepRelation relation = relate();
    // One spindle turns every sweep of a detector setting, so the sign of its axis is the setting's, not a
    // sweep's: each run decides it on its own frames (the axis-sign rescue), and a sweep that indexes only part
    // of its frames, or a wrong lattice, at the file's sign may never try the other. The sweeps placed on the
    // reference's axes - the crystal's lattice found - say which sign the spindle has; where more of them
    // turned it opposite to their files' axis than kept it, every run of the setting from here on starts from
    // the opposite sign, and its own rescue can still turn it back.
    for (const std::vector<size_t> &setting : DetectorSettings(members)) {
        int flipped = 0, kept = 0;
        for (const size_t k : setting) {
            const std::string &decision = relation.sweeps[k].decision;
            if (members[k].merged.empty() || decision == "no merge" || decision == "no axes"
                || decision == "twin overlap")
                continue;
            ++(members[k].axis_flipped ? flipped : kept);
        }
        if (flipped <= kept)
            continue;
        logger.Info("Detector setting of sweep {}: {} of the {} sweeps placed on the reference's axes turned the "
                    "spindle opposite to their files' axis, {} kept it - its sweeps run again from the opposite "
                    "sign", setting.front() + 1, flipped, flipped + kept, kept);
        for (const size_t k : setting)
            start_flipped[k] = true;
    }
    bool replaced = false;   // a sweep's run replaced by its run again: the relation is made again
    int target = SharedCellTarget(members, relation);
    std::vector<std::optional<UnitCell>> rescue_cell(members.size());
    for (size_t k = 0; target >= 0 && !fixed_reference_unit_cell && k < members.size(); ++k) {
        const std::string &decision = relation.sweeps[k].decision;
        if (decision == "no merge" || decision == "no axes")
            rescue_cell[k] = members[target].cell;
    }
    const auto rescue = [&](const std::vector<size_t> &sweeps) {
        std::vector<size_t> again_known;
        for (const size_t k : sweeps)
            if (rescue_cell[k])
                again_known.push_back(k);
        RunSweeps(again_known, [&](RugnuxCli &from, size_t k) {
            from.logger.Info("Sweep {}: {}; processed again given sweep {}'s cell", k + 1,
                             relation.sweeps[k].why_left_out, target + 1);
            return run_member(from, k, std::nullopt, rescue_cell[k], "_known", false, std::nullopt,
                              DistanceCheck::Left);
        }, [&](size_t k, JointMemberSweep &again) {
            log_run(k, again);
            if (!again.merged.empty()) {
                members[k] = std::move(again);
                replaced = true;
            }
            return true;
        });
    };

    // Sweeps whose files give one geometry - distance, beam centre, wavelength - were taken at one detector
    // setting, so they share one detector distance. A short sweep cannot measure its own: near the beam a longer
    // distance and a larger cell move every spot alike, each sweep's fit wanders along that direction on its own,
    // and the relation then compares cells that differ by what is no difference of the crystals (simulated 15
    // degree wedges: every one walked 1.2-1.5 % off the true distance, its cell as far off, and the joint merge
    // refused them). But a file's distance can itself be wrong, and then every sweep leaves it alike (four
    // sweeps of one crystal: header 103 mm, each at 106-108 mm on its own; held at 103 their cells came out 3-4 %
    // short). So both are carried: every sweep of the setting that left the files' distance is processed again
    // with the distance held there, and the setting keeps the hypothesis under which its sweeps' cells agree -
    // the sweeps of one crystal form share a cell, and the geometry that is right is the one that gives it to all
    // of them (simulated wedges: the cells' spread 0.12 % at their own distances, 0.02 % held at the true one;
    // the wrong header above: 0.01 % at their own, 0.28 % held) - the files' distance on a tie, as one detector
    // setting is what the files say. Neither the held-out residual against the other sweeps nor the count of
    // sweeps the relation joins can decide it: a sweep integrated at a wrong distance carries less of the
    // intensities' signal, so adding it disturbs their merge less, and a relation that joins nearly every sweep
    // under both hypotheses (50 simulated wedges: 47 against 48) cannot tell them apart.
    //
    // The sweeps' first runs left their distance checks (Rugnux::FixedPointDistance) to this point: where the
    // setting's sweeps together fit one distance that predicts their spots better than the files' does, that
    // distance is measured on more frames than any one sweep's check reads, and it answers the question for each
    // of them - the check would have walked each sweep's distance on its own frames only (a short sweep's
    // walks never came to a point: the moves asked for grow with the distance). Where the setting does not
    // answer it, every sweep whose check was left is processed again with it, as its own run would have been.
    // The same holds for the cell a failed sweep is given: where the setting's distance is taken, the sweep is
    // given it in its run at that distance; where not, it is processed again given it first.
    const auto check_own_distances = [&](const std::vector<size_t> &sweeps) {
        std::vector<size_t> again_own;
        for (const size_t k : sweeps)
            if (members[k].distance_check_deferred)
                again_own.push_back(k);
        // What the runs read of a member is copied: ended replaces members as the runs come in.
        std::vector<std::optional<UnitCell>> own_cell(members.size());
        std::vector<bool> own_triclinic(members.size(), false);
        for (const size_t k : again_own) {
            own_cell[k] = members[k].given_cell;
            own_triclinic[k] = !members[k].given_cell && members[k].triclinic_hypothesis;
        }
        // In its first run's lattice hypothesis, which made the run being checked; where the check leaves the header
        // distance standing, that run is what the rest would make again, and it stands.
        RunSweeps(again_own, [&](RugnuxCli &from, size_t k) {
            from.logger.Info("Sweep {}: its detector setting does not decide its distance; processed again with the "
                             "distance check", k + 1);
            return run_member(from, k, std::nullopt, own_cell[k], "_own", false, std::nullopt, DistanceCheck::Alone,
                              own_triclinic[k]);
        }, [&](size_t k, JointMemberSweep &again) {
            if (again.distance_check_stood) {
                logger.Info("Sweep {}: the distance check leaves the header distance standing; its first run stands",
                            k + 1);
                return true;
            }
            log_run(k, again);
            if (!again.merged.empty()) {
                members[k] = std::move(again);
                replaced = true;
            }
            return true;
        });
    };
    const auto merged_of = [&](const std::vector<size_t> &sweeps) {
        std::vector<size_t> out;
        for (const size_t k : sweeps)
            if (!members[k].merged.empty())
                out.push_back(k);
        return out;
    };
    for (const std::vector<size_t> &whole_setting : DetectorSettings(members)) {
        const size_t first = whole_setting.front();
        // The setting's distance and beam centre: the files', or fitted on all its sweeps' frames together where
        // that predicts the spots it was not fitted to better (PooledSettingDistance) - the beam on its own gain, the
        // distance on its gain beyond the beam's.
        double header_mm = members[first].header_distance_mm;
        std::optional<std::array<float, 2>> setting_beam, setting_tilt;
        std::vector<size_t> setting = merged_of(whole_setting);
        if (setting.size() >= 2 && relation.reference >= 0) {
            const SettingDistance pooled = PooledSettingDistance(members, setting, members[relation.reference].cell,
                                                                 static_cast<size_t>(nthreads > 0 ? nthreads : AvailableCpus()),
                                                                 members[relation.reference].space_group.centring_type());
            logger.Info("Detector setting of sweep {}: fitted on its sweeps' frames together at their runs' tilt ({:.3f}, "
                        "{:.3f} deg), {:.2f} mm at ({:.2f}, {:.2f}) px against the files' {:.2f} mm at ({:.2f}, {:.2f}) "
                        "px; on held-out frames the fitted beam alone predicts the spots better than the files' geometry "
                        "by {:.3f} +- {:.3f} px^2 per frame, the distance fitted beside it better than the beam alone by "
                        "{:.3f} +- {:.3f}, the tilt fitted as well better again by {:.3f} +- {:.3f} (tilt {:.3f}, {:.3f} "
                        "deg), over {} frames: {}", first + 1, pooled.rot1_rad * 180.0 / PI, pooled.rot2_rad * 180.0 / PI,
                        pooled.distance_mm, pooled.beam_x_px, pooled.beam_y_px, header_mm,
                        members[first].header_beam_x_px, members[first].header_beam_y_px, pooled.beam_gain,
                        pooled.beam_gain_se, pooled.gain, pooled.gain_se, pooled.tilt_gain, pooled.tilt_gain_se,
                        pooled.fitted_rot1_rad * 180.0 / PI, pooled.fitted_rot2_rad * 180.0 / PI, pooled.frames,
                        pooled.tilt_adopted ? "the fitted distance, beam and tilt are the setting's"
                        : pooled.adopted    ? "the fitted distance and beam are the setting's, at the runs' tilt"
                                            : "the files' geometry stands");
            if (pooled.adopted) {
                header_mm = pooled.distance_mm;
                setting_beam = std::array<float, 2>{static_cast<float>(pooled.beam_x_px),
                                                    static_cast<float>(pooled.beam_y_px)};
                setting_tilt = std::array<float, 2>{static_cast<float>(pooled.fitted_rot1_rad),
                                                    static_cast<float>(pooled.fitted_rot2_rad)};
            }
        }
        if (!setting_beam) {
            rescue(whole_setting);
            check_own_distances(whole_setting);
            setting = merged_of(whole_setting);
            if (setting.size() < 2)
                continue;
        }
        // At the setting's distance: every sweep of it, a failed one given the cell; at the files', those that
        // left it.
        std::vector<JointMemberSweep> shared = members;
        int processed_again = 0;
        std::vector<size_t> again_held;
        std::vector<double> ended_at(members.size(), NAN);
        for (const size_t k : setting_beam ? whole_setting : setting) {
            if (!setting_beam && std::fabs(members[k].distance_mm - header_mm) < 1e-3 * header_mm)
                continue;
            again_held.push_back(k);
            ended_at[k] = members[k].distance_mm;
        }
        // Its lattice held as its first run ended: where that run took the triclinic hypothesis, the run held there
        // is that hypothesis's alone.
        std::vector<bool> held_triclinic(members.size(), false);
        for (const size_t k : again_held)
            held_triclinic[k] = !(setting_beam && rescue_cell[k]) && members[k].triclinic_hypothesis;
        RunSweeps(again_held, [&](RugnuxCli &from, size_t k) {
            from.logger.Info("Sweep {}: ended at {:.2f} mm; processed again at its detector setting's {:.2f} mm, held{}",
                             k + 1, ended_at[k], header_mm,
                             setting_beam && rescue_cell[k] ? fmt::format(", given sweep {}'s cell", target + 1) : "");
            return run_member(from, k, static_cast<float>(header_mm), setting_beam ? rescue_cell[k] : std::nullopt,
                              "_held", true, setting_beam, DistanceCheck::Run, held_triclinic[k], setting_tilt);
        }, [&](size_t k, JointMemberSweep &again) {
            log_run(k, again);
            if (!again.merged.empty()) {
                again.reprocessed_from_mm = members[k].distance_mm;
                shared[k] = std::move(again);
                ++processed_again;
            }
            return true;
        });
        if (processed_again == 0) {
            if (setting_beam)
                rescue(whole_setting);
            continue;
        }
        // The two hypotheses are told apart by their cells where the spreads differ by more than their own errors
        // (twice the combined standard error). Where they do not, the cells cannot say, and the signal the sweeps'
        // merges measured under each does (MergedSignal, summed over the setting): two sweeps of one crystal whose
        // cells spread by 0.001% and 0.000% were otherwise decided on the rounding of a cell.
        const double spread_own = CellSpread(members, setting), spread_shared = CellSpread(shared, setting);
        const double spread_se = std::hypot(CellSpreadUncertainty(members, setting), CellSpreadUncertainty(shared, setting));
        const bool cells_decide = std::fabs(spread_shared - spread_own) > 2.0 * spread_se;
        int64_t signal_own = 0, signal_shared = 0;
        for (const size_t k : setting) {
            signal_own += MergedSignal(members[k]);
            signal_shared += MergedSignal(shared[k]);
        }
        // The signal is a count, with the Poisson error of the counts it is made of: where it cannot tell the two
        // hypotheses apart either (two sweeps of one crystal: 75122 against 75166), the setting's geometry stands, as
        // one detector setting is what the files say.
        const double signal_se = std::sqrt(static_cast<double>(std::abs(signal_shared) + std::abs(signal_own)));
        const bool signal_decides = std::fabs(static_cast<double>(signal_shared - signal_own)) > 2.0 * signal_se;
        const bool keep_shared = cells_decide     ? spread_shared < spread_own
                                 : signal_decides ? signal_shared > signal_own
                                                  : true;
        logger.Info("Detector setting of sweep {} ({} sweeps at {:.2f} mm): {} processed again held there; their cells "
                    "spread by {:.3f}% at the setting's distance, {:.3f}% at their own (+- {:.3f}%){}: {}", first + 1,
                    setting.size(), header_mm, processed_again, 100.0 * spread_shared, 100.0 * spread_own,
                    100.0 * spread_se,
                    cells_decide ? ""
                                 : fmt::format(", which the cells cannot tell apart; their merges measured a signal of "
                                               "{} reflections at the setting's distance, {} at their own (+- {:.0f})",
                                               signal_shared, signal_own, signal_se),
                    keep_shared ? "the setting's distance is held for all of them"
                                : "each sweep keeps its own distance");
        if (!keep_shared) {
            // Each at its own distance: the failed sweeps are given the cell there, as on a setting that keeps the
            // files' distance.
            if (setting_beam)
                rescue(whole_setting);
            continue;
        }
        members = std::move(shared);
        for (const size_t k : setting_beam ? whole_setting : setting)
            if (!members[k].merged.empty())
                members[k].distance_shared = true;
        replaced = true;
    }
    if (replaced) {
        relation = relate();
        target = SharedCellTarget(members, relation);
        replaced = false;
    }

    // Every sweep with a merge - joined or not, the ones just rescued too - on the target sweep's cell: a cell off
    // by a few percent is itself a reason for intensities to disagree, or for a sweep not to be put on the
    // reference's axes at all, so the join is decided after this, on the runs it keeps. A sweep whose cell is off
    // the target's is processed again from the distance that would make the two agree - unless the two are
    // different lattices, whose volumes are a whole multiple (2 or more) apart. On the reference's axes, the
    // second run replaces the first only where it agrees better with the joined sweeps' intensities
    // (HeldOutAgainst) by more than the two residuals' errors, or, where the residuals cannot tell the two runs
    // apart, where its merge measured more signal (MergedSignal) beyond its error; on none, there is nothing to
    // compare, and the relation made again below decides on its intensities. Never at a loss of observations: a distance is not
    // changed on noise, and a run that integrates fewer reflections does not measure them better.
    // The runs again are made first, side by side, and taken one after another in the order of the sweeps.
    std::vector<size_t> again_cell;
    std::vector<double> cell_scale(members.size(), NAN);
    std::vector<float> cell_distance(members.size(), NAN);
    for (size_t k = 0; target >= 0 && k < members.size(); ++k) {
        const std::string &decision = relation.sweeps[k].decision;
        if (decision == "no merge" || static_cast<int>(k) == target || !std::isfinite(members[k].distance_mm)
            || members[k].distance_shared)
            continue;
        const double scale = VolumeLength(members[target].cell) / VolumeLength(members[k].cell);
        const double volume_ratio = scale * scale * scale;
        if (std::fabs(scale - 1.0) <= SHARED_CELL_AGREEMENT || std::max(volume_ratio, 1.0 / volume_ratio) >= 1.5)
            continue;
        again_cell.push_back(k);
        cell_scale[k] = scale;
        cell_distance[k] = static_cast<float>(members[k].distance_mm * scale);
    }
    RunSweeps(again_cell, [&](RugnuxCli &from, size_t k) {
        from.logger.Info("Sweep {}: its cell is {:+.2f}% off sweep {}'s; processed again from {:.2f} mm", k + 1,
                         100.0 * (1.0 / cell_scale[k] - 1.0), target + 1, cell_distance[k]);
        return run_member(from, k, cell_distance[k], std::nullopt, "_cell");
    }, [&](size_t k, JointMemberSweep &again) {
        log_run(k, again);
        const std::string &decision = relation.sweeps[k].decision;
        if (again.merged.empty())
            return true;
        const bool no_loss = again.fulls.size() >= members[k].fulls.size();
        bool better = true;
        if (decision == "no axes")
            logger.Info("Sweep {}: on no axes of the reference at its own cell, so nothing to compare; {} fulls there "
                        "({:.3f} {:.3f} {:.3f}), {} processed again ({:.3f} {:.3f} {:.3f}): {}", k + 1,
                        members[k].fulls.size(), members[k].cell.a, members[k].cell.b, members[k].cell.c,
                        again.fulls.size(), again.cell.a, again.cell.b, again.cell.c,
                        no_loss ? "the second run is taken" : "the first run stands - the second has fewer fulls");
        else {
            // Against the merge of the other joined sweeps, the target first (the scale).
            std::vector<const JointMemberSweep *> base{&members[target]};
            std::vector<gemmi::Op> base_cob{relation.sweeps[target].cob};
            for (size_t j = 0; j < members.size(); ++j)
                if (relation.sweeps[j].included && j != k && static_cast<int>(j) != target) {
                    base.push_back(&members[j]);
                    base_cob.push_back(relation.sweeps[j].cob);
                }
            const JointMemberSweep &reference = members[relation.reference];
            const std::vector<HeldOutGain> gains = HeldOutAgainst(base, base_cob, reference, {&members[k], &again});
            const HeldOutGain &before = gains[0], &after = gains[1];
            const double gain = before.change - after.change;
            const bool residual_decides = std::isfinite(gain) && std::fabs(gain) > 2.0 * std::hypot(before.se, after.se);
            // Where the residual cannot tell the two runs apart, the signal their merges measured does, with the
            // Poisson error of its counts, as for a detector setting's distance. The cells cannot: the second run
            // started from the distance that makes its cell agree. The residual is blind to most of what a wrong
            // distance does to intensities - a loss growing with resolution, which its scale per shell takes out -
            // and a sweep that adds a fifth of the weight of the reflections it shares with the joined ones moves
            // the median residual by noise alone (a reference sweep 1.2% short: +0.01% +- 0.01% at its own cell,
            // +0.02% +- 0.13% processed again, half the reflections better and half worse in both).
            const int64_t signal_own = MergedSignal(members[k]), signal_again = MergedSignal(again);
            const double signal_se = std::sqrt(static_cast<double>(std::abs(signal_own) + std::abs(signal_again)));
            const bool signal_decides = std::fabs(static_cast<double>(signal_again - signal_own)) > 2.0 * signal_se;
            better = residual_decides ? gain > 0 : signal_decides && signal_again > signal_own;
            logger.Info("Sweep {}: against the joined sweeps (scale: sweep {}), held-out residual {:+.2f}% +- {:.2f}% "
                        "at its own cell ({:.3f} {:.3f} {:.3f}, {} fulls), {:+.2f}% +- {:.2f}% processed again ({:.3f} "
                        "{:.3f} {:.3f}, {} fulls){}: {}", k + 1, target + 1, 100.0 * before.change, 100.0 * before.se,
                        members[k].cell.a, members[k].cell.b, members[k].cell.c, members[k].fulls.size(),
                        100.0 * after.change, 100.0 * after.se, again.cell.a, again.cell.b, again.cell.c,
                        again.fulls.size(),
                        residual_decides ? ""
                                         : fmt::format(", which the residual cannot tell apart; their merges measured a "
                                                       "signal of {} reflections at its own cell, {} processed again "
                                                       "(+- {:.0f})", signal_own, signal_again, signal_se),
                        !better ? "the first run stands - the second agrees no better beyond the errors"
                        : !no_loss ? "the first run stands - the second has fewer fulls"
                                   : "the second run is taken");
        }
        if (better && no_loss) {
            again.reprocessed_from_mm = members[k].distance_mm;
            members[k] = std::move(again);
            replaced = true;
        }
        return true;
    });

    // On one set of axes, and laid end to end: the second level's input.
    if (replaced)
        relation = relate();
    if (relation.reference < 0 || members[relation.reference].fulls.empty()) {
        logger.Error("No sweep merged on its own, so there is nothing to merge jointly");
        return EXIT_FAILURE;
    }
    // The sweeps as the joint merges will take them, the runs made again included.
    if (!joint_merge_fits(members))
        return EXIT_FAILURE;
    // A sweep of a degree or two, merged on its own, is in P1: it is too short to show its symmetry, and in
    // P1 it shares a handful of reflections with any other sweep and with the merge of the sweeps placed, so
    // most of such sweeps are on no axes. The joint merge of the sweeps that were placed has decided its
    // space group on all of them; expanded by it, it covers the sphere, and each sweep left on no axes is
    // asked again against it - a merge written nowhere, the probe, before the joint merge itself.
    const auto on_no_axes = [&] {
        return std::count_if(relation.sweeps.begin(), relation.sweeps.end(),
                             [](const JointSweepRelation::Sweep &s) { return s.decision == "no axes"; });
    };
    // A joint merge of the sweeps as `relation` places them, written nowhere and with no model: a probe, for what
    // the joint merge decides before the merge that is the answer.
    const auto probe_joint = [&](const std::string &label) -> std::optional<MergedOutput> {
        const JointMemberSweep &ref = members[relation.reference];
        ReturnFreeHeap();
        JointMergeInput probe_input = BuildJointMergeInput(members, relation);
        RugnuxInputRun probe(*this);
        probe.input_files = {inputs[relation.reference]};
        probe.log_open = false;
        if (!output_prefix.empty())
            probe.output_prefix = output_prefix + "_" + label;
        probe.sweep_member = true;
        int rc;
        try {
            rc = probe.PrepareRugnuxInput();
            if (rc == RUGNUX_CONTINUE) {
                ScalingSettings s = probe.experiment.GetScalingSettings();
                s.SweepSegments(probe_input.segments);
                s.SearchMinZeta(0.0);
                probe.experiment.ImportScalingSettings(s);
                probe.config.sweep_member = true;
                probe.config.model.reset();
                probe.config.force_mr = false;
                probe.config.image_sink = nullptr;
                probe.config.rotation_postrefine_geometry = false;
                probe.config.export_unmerged = false;
                probe.config.export_unmerged_partials = false;
                probe.integrated_request = RugnuxInputRun::IntegratedRequest{
                        std::move(probe_input.outcomes), CrystalLattice(ref.cell),
                        LatticeMessage{.centering = ref.space_group.centring_type(), .niggli_class = 0,
                                       .crystal_system = ref.space_group.crystal_system()},
                        JointSegmentIce(members, probe_input)};
                rc = probe.RunPreparedInput();
            }
        } catch (const RugnuxInputFailed &f) {
            rc = f.code;
        }
        if (probe.log_file_sink)
            log_sinks->remove_sink(probe.log_file_sink);
        if (rc == EXIT_SUCCESS && probe.member_result && probe.member_result->outputs
            && probe.member_result->outputs->merged)
            return std::move(*probe.member_result->outputs->merged);
        return std::nullopt;
    };
    if (on_no_axes() > 0) {
        const JointMemberSweep &ref = members[relation.reference];
        if (const std::optional<MergedOutput> probe_merge = probe_joint("probe")) {
            const MergedOutput &merged = *probe_merge;
            const JointMergeOnReference on_ref = JointMergeOnReferenceAxes(
                    merged.reflections, merged.cell, merged.experiment.GetSpaceGroupOrP1(), ref);
            const auto before = on_no_axes();
            if (!on_ref.merged.empty()) {
                // In the probe's group, where it has a setting on the reference's axes.
                relation = relate(&on_ref.merged, on_ref.group);
                logger.Info("Joint probe of {} sweeps in {}: {} sweeps were on no axes, {} are now",
                            std::count_if(relation.sweeps.begin(), relation.sweeps.end(),
                                          [](const JointSweepRelation::Sweep &s) { return s.included; }),
                            merged.experiment.GetSpaceGroupOrP1().xhm(), before, on_no_axes());
            }
        } else
            logger.Warning("The joint probe merged nothing; the sweeps on no axes stay out");
    }
    // The rocking width, decided where the merge has multiplicity: the joint merge made once with every sweep's
    // fulls under the single width and once under the width each sweep fitted beside it, and the second taken
    // where the data's own agreement says it is the better merge (CompareMergeAgreement), as a single sweep
    // decides its own.
    const bool width_hypotheses = std::any_of(members.begin(), members.end(),
                                              [](const JointMemberSweep &m) { return !m.rocking_width_fulls.empty(); });
    if (width_hypotheses) {
        const size_t compare_threads = static_cast<size_t>(nthreads > 0 ? nthreads : AvailableCpus());
        // Of the first merge, only what the comparison reads is kept while the second is made: its fulls are as
        // many as the merge's observations.
        std::optional<int> single_group;
        MergeAgreementTerms single_terms;
        if (const std::optional<MergedOutput> single = probe_joint("width_single")) {
            single_group = single->experiment.GetSpaceGroupOrP1().number;
            single_terms = MergeAgreementTermsOf(single->reflections, single->scaled_fulls,
                                                 single->experiment.GetSpaceGroupOrP1(), compare_threads);
        }
        for (JointMemberSweep &m : members)
            if (!m.rocking_width_fulls.empty())
                std::swap(m.fulls, m.rocking_width_fulls);
        const std::optional<MergedOutput> fitted = probe_joint("width_fitted");
        bool take_fitted = false;
        if (single_group && fitted && *single_group == fitted->experiment.GetSpaceGroupOrP1().number) {
            const auto c = CompareMergeAgreement(single_terms,
                                                 MergeAgreementTermsOf(fitted->reflections, fitted->scaled_fulls,
                                                                       fitted->experiment.GetSpaceGroupOrP1(),
                                                                       compare_threads),
                                                 compare_threads);
            take_fitted = c.prefer_b;
            logger.Info("Rocking width of the joint merge: each sweep's fitted width against the single width - {} - {}",
                        take_fitted ? "adopted" : "not adopted", c.reason);
        } else
            logger.Info("Rocking width of the joint merge: the two merges cannot be compared (one failed, or they "
                        "chose different groups) - the single width stays");
        if (!take_fitted)
            for (JointMemberSweep &m : members)
                if (!m.rocking_width_fulls.empty())
                    std::swap(m.fulls, m.rocking_width_fulls);
    }
    for (size_t k = 0; k < members.size(); k++) {
        const auto &r = relation.sweeps[k];
        if (static_cast<int>(k) == relation.reference)
            logger.Info("Sweep {}: the reference the others are put on the axes of (ISa {:.1f})", k + 1,
                        members[k].isa);
        else if (r.included)
            logger.Info("Sweep {}: put on the reference's axes by {} (CC {:.3f}, {:.3f} as indexed), isomorphism "
                        "ratio {:.3f} +- {:.3f} on {} reflections, {}{}", k + 1, IndexTriplet(HklOperator(r.cob)), r.cc,
                        r.identity_cc, r.iso_ratio, r.iso_se, r.iso_n, r.decision,
                        std::isfinite(r.held_out_change)
                        ? fmt::format(" (held-out residual {:+.2f}% +- {:.2f}% on {} reflections, {} unique added)",
                                      100.0 * r.held_out_change, 100.0 * r.held_out_se, r.held_out_n,
                                      r.held_out_added)
                        : std::string());
        else
            logger.Warning("Sweep {} is left out of the joint merge: {}", k + 1,
                           r.why_left_out.empty() ? std::string("it gave no merge") : r.why_left_out);
    }
    ReturnFreeHeap();
    JointMergeInput input = BuildJointMergeInput(members, relation);
    // The joint merge works on its own copy of the fulls (input.outcomes): the members' go, so that a large
    // cell's sweeps are not held twice.
    // (Assigned an empty vector, not {}: that is an assignment from an empty list, which keeps the memory.)
    for (JointMemberSweep &m : members) {
        m.fulls = std::vector<ScaledFull>();
        m.rocking_width_fulls = std::vector<ScaledFull>();
        m.merged = std::vector<MergedReflection>();
    }
    if (input.segments.size() < 2)
        logger.Warning("Only {} sweep goes into the joint merge", input.segments.size());

    // The joint merge, in the reference sweep's setup, writing what a run writes.
    const JointMemberSweep &ref = members[relation.reference];
    RugnuxInputRun joint(*this);
    joint.input_files = {inputs[relation.reference]};
    if (log_open)
        SetLogFile(output_prefix + "_log.txt");
    int rc;
    try {
        rc = joint.PrepareRugnuxInput();
        if (rc != RUGNUX_CONTINUE)
            return rc;
        ScalingSettings s = joint.experiment.GetScalingSettings();
        s.SweepSegments(input.segments);
        // The fulls come in pre-combined, at zeta 1 (BuildJointMergeInput), so a search arm of the
        // well-measured observations only would read all of them again: one search.
        s.SearchMinZeta(0.0);
        joint.experiment.ImportScalingSettings(s);
        joint.config.rotation_postrefine_geometry = false;
        joint.config.export_unmerged = false;
        joint.config.export_unmerged_partials = false;
        joint.config.image_sink = nullptr;
        joint.integrated_request = RugnuxInputRun::IntegratedRequest{
                std::move(input.outcomes), CrystalLattice(ref.cell),
                LatticeMessage{.centering = ref.space_group.centring_type(), .niggli_class = 0,
                               .crystal_system = ref.space_group.crystal_system()},
                JointSegmentIce(members, input)};
        logger.Info("Joint merge of {} sweeps, {} frames", input.segments.size(),
                    joint.integrated_request->outcomes.size());
        joint.integrated_finish = [&](ProcessResult &result) {
            const int64_t base = JointBatchBase(input);
            result.joint_reference_sweep = relation.reference;
            // The joint merge's fulls carry no detector positions to fit the cell's e.s.d.s to (CellEsd.h): the
            // reference sweep's, on the axes the joint merge is made on, stand in for them in the .ins and the
            // mmCIF.
            if (!result.cell_esd)
                result.cell_esd = ref.cell_esd;
            if (result.outputs && result.outputs->merged && !result.outputs->merged->cell_esd)
                result.outputs->merged->cell_esd = result.cell_esd;
            for (size_t k = 0; k < members.size(); ++k) {
                ProcessResult::JointSweep w;
                w.input = inputs[k];
                w.images = members[k].n_frames;
                w.included = relation.sweeps[k].included;
                if (std::isfinite(members[k].d_min)) {
                    w.space_group_alone = members[k].space_group.xhm();
                    w.cell_alone = members[k].cell;
                    w.cc_half_alone = members[k].cc_half;
                    w.cc_anom_alone = members[k].cc_anom;
                    w.completeness_alone = members[k].completeness;
                    w.d_min_alone = members[k].d_min;
                }
                for (size_t s = 0; s < input.segment_sweep.size(); ++s)
                    if (input.segment_sweep[s] == static_cast<int>(k)) {
                        w.segment = static_cast<int>(s);
                        w.batch_first = (s + 1) * base + 1;
                        w.batch_last = (s + 1) * base + input.segments[s].n_frames;
                    }
                w.reindex_op = IndexTriplet(HklOperator(relation.sweeps[k].cob));
                w.reindex_cc = relation.sweeps[k].cc;
                w.isomorphism_ratio = relation.sweeps[k].iso_ratio;
                w.isomorphism_se = relation.sweeps[k].iso_se;
                w.decision = relation.sweeps[k].decision;
                w.distance_mm = members[k].distance_mm;
                w.reprocessed_from_mm = members[k].reprocessed_from_mm;
                w.held_out_change = relation.sweeps[k].held_out_change;
                w.held_out_se = relation.sweeps[k].held_out_se;
                w.held_out_added = relation.sweeps[k].held_out_added;
                if (!w.included)
                    result.warnings.push_back({PathologyCode::SWEEP_LEFT_OUT, fmt::format(
                            "Sweep {} ({}) is not in the joint merge: {}", k + 1, inputs[k],
                            relation.sweeps[k].why_left_out.empty() ? std::string("it gave no merge")
                                                                    : relation.sweeps[k].why_left_out)});
                result.joint_sweeps.push_back(std::move(w));
            }
            // The joint table's rows are the sweeps' frames end to end: each says which sweep and frame it is,
            // the sweep numbered as SWEEP_k_ in the report (every input given, joined or not).
            if (result.outputs && result.outputs->plot) {
                for (const std::string &in : inputs)
                    result.outputs->plot->dataset_files.push_back(std::filesystem::absolute(in).lexically_normal().string());
                for (size_t seg = 0; seg < input.segments.size(); ++seg)
                    FillJointPlotRows(*result.outputs->plot, input.segments[seg].first_frame,
                                      input.segment_sweep[seg] + 1, members[input.segment_sweep[seg]].plot);
            }
            if (result.outputs && result.outputs->merged && RugnuxExportUnmerged(export_unmerged, true)) {
                const MergedOutput &merged = *result.outputs->merged;
                std::vector<std::string> history{"From Rugnux " + jfjoch_version() + ", data reduction",
                                                 fmt::format("Joint merge of {} sweeps", input.segments.size())};
                result.outputs->unmerged = JointUnmergedMtzTable(merged.scaled_fulls, merged.cell,
                                                                 merged.experiment.GetSpaceGroupOrP1(), members, input,
                                                                 merged.experiment.GetWavelength_A(), history);
            }
        };
        rc = joint.RunPreparedInput();
    } catch (const RugnuxInputFailed &f) {
        rc = f.code;
    }
    return rc;
}

// The body of main. Settings setters and the pipeline itself throw JFJochException on input the parser
// cannot reject on its own (a resolution limit of zero, a distance of zero, a polarisation above one,
// an unreadable file), so main wraps this and reports rather than letting the exception terminate the
// process with no diagnostic and exit code 134.
static int RunRugnux(int argc, char **argv, bool no_gpu) {
    // The whole invocation, reported at the end and written into the results report. Started before
    // anything else so it covers reading the file and setting up as well as the processing.
    const auto invocation_start = std::chrono::steady_clock::now();
    RunProvenance provenance;
    provenance.command_line = JoinCommandLine(argc, argv);
    provenance.gpu_count = get_gpu_count();
#ifdef __APPLE__
    // Without CUDA, the Bragg integration's integer pixel work runs on the Apple GPU (MXAnalysisWithoutFPGA).
    const std::string metal_device = BraggIntegrationEngineMetal::DeviceName();
#else
    const std::string metal_device;
#endif
    provenance.gpu_description = get_gpu_description();

    // The terminal shows the run as steps (RugnuxConsole) and every Logger writes to the log file
    // instead; with -v the whole log is on the terminal as well. -v is looked for here, before the
    // options are parsed, because the parser already logs.
    bool verbose = false;
    for (int i = 1; i < argc; i++)
        if (std::strcmp(argv[i], "-v") == 0 || std::strcmp(argv[i], "--verbose") == 0)
            verbose = true;
    g_console = std::make_shared<RugnuxConsole>(verbose);
    std::atexit(CloseConsoleOnExit);
    InstallFailureHandlers();
    // Files with an older time than this are not this run's (the margin covers coarse file times).
    const auto files_since = std::filesystem::file_time_type::clock::now() - std::chrono::seconds(2);
    auto log_sinks = std::make_shared<spdlog::sinks::dist_sink_mt>();
    // What is logged before the log file can be opened - its name comes from -o - waits here.
    auto early_log = std::make_shared<spdlog::sinks::ringbuffer_sink_mt>(10000);
    if (verbose)
        log_sinks->add_sink(std::make_shared<spdlog::sinks::stdout_color_sink_mt>());
    else {
        g_console_sink = MakeConsoleSink(g_console);
        log_sinks->add_sink(g_console_sink);
    }
    log_sinks->add_sink(early_log);
    Logger::RouteAll(log_sinks);
    // The HDF5 library prints its own error stack on stderr; every failure it reports reaches the
    // reader as an error code anyway, which is turned into a message there.
    H5Eset_auto2(H5E_DEFAULT, nullptr, nullptr);

    PrintBanner(*g_console);

    Logger logger("rugnux");
#ifdef JFJOCH_USE_CUDA
    const char *build = "CUDA build";
#else
    const char *build = "CPU build";
#endif
    logger.Info("rugnux Version {}{} - {}", jfjoch_version(),
                jfjoch_git_sha1().empty() ? std::string()
                : fmt::format(" (git {} {})", jfjoch_git_sha1().substr(0, 6), jfjoch_git_date()), build);
    logger.Info("Build flags: {}", jfjoch_build_cxx_flags().empty() ? "none" : jfjoch_build_cxx_flags());
    logger.Info("Build: {}", jfjoch_build_info(true));
    logger.Info("Command line: {}", provenance.command_line);
    logger.Info("GPU: {}", no_gpu ? std::string("not used (--no-gpu) - running on the CPU")
            : provenance.gpu_count > 0 ? fmt::format("{} ({} visible)", provenance.gpu_description, provenance.gpu_count)
            : !metal_device.empty() ? fmt::format("{} through Metal, for the Bragg integration only - the rest runs on the CPU", metal_device)
            : std::string("none visible - running on the CPU"));
    RegisterHDF5Filter();

    RugnuxCli cli(no_gpu, invocation_start, provenance, metal_device, files_since, log_sinks, early_log);
    if (const int rc = cli.Parse(argc, argv); rc != RUGNUX_CONTINUE)
        return rc;
    return cli.Run();
}

int main(int argc, char **argv) {
    try {
        // Before anything creates a CUDA context, which fixes the flags for the device. A thread
        // waiting on the GPU then sleeps instead of spinning on a core - measured on a 16M rotation
        // run, a fifth of all CPU time went to that spinning, with no change in wall time either way.
        // --no-gpu is looked for here, ahead of the parser, because that already asks CUDA for the devices.
        bool no_gpu = false;
        for (int i = 1; i < argc; i++)
            if (std::strcmp(argv[i], "--no-gpu") == 0)
                no_gpu = true;
        if (no_gpu)
            hide_gpus();
        set_gpu_blocking_sync();
        enable_gpu_numa_binding();
        const int ret = RunRugnux(argc, argv, no_gpu);
        // Everything that used a card has been destroyed with the run.
        release_gpu_contexts();
        return ret;
    } catch (const std::exception &e) {
        Logger("rugnux").Error("{}", FailureText(e));
        return EXIT_FAILURE;
    }
}
