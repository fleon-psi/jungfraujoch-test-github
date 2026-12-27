// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <string>

#include "Rugnux.h"   // ProcessConfig, ProcessMode
#include "../reader/ModuleGeometryFile.h"

class DiffractionExperiment;

// The rugnux option that takes a module geometry file of this kind (docs/RUGNUX_CLI.md): --crystfel-geometry
// where a CrystFEL geometry lays out the frames of the input (lays_out_frames: an HDF5 file that states no
// detector), --module-geometry where it, or an NXmx file, only places the modules of an input read by what it
// states, --module-placement for a module placement file. Empty for no geometry.
std::string RugnuxGeometryOption(ModuleGeometryKind kind, bool lays_out_frames);

// Reconstruct an equivalent rugnux command line (including --mode azint / calibration) for a
// configured run, so a job set up in the GUI can be handed off to a cluster. Covers the settings that
// matter for the run, not every obscure flag; geometry is taken from the input file, so geometry
// overrides are not emitted - except the module geometry file the run was set up with
// (config.geometry_path), which the input does not hold. calibrant_name is only used by ProcessMode::Calibration - the config
// carries the calibrant's rings, and --calibrant takes the name they were resolved from.
// output_prefix and write_process_h5 are where the run puts its files and whether a merging run writes
// its _process.h5 too.
std::string RugnuxCommandLine(const ProcessConfig &config,
                                     const DiffractionExperiment &experiment,
                                     const std::string &input_file,
                                     const std::string &output_prefix,
                                     bool write_process_h5,
                                     const std::string &calibrant_name = "");
