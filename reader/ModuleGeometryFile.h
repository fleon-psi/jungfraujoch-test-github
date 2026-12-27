// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <string>

#include "../common/DetectorModules.h"
#include "../common/DiffractionExperiment.h"

// A file that says where the modules of a detector are (docs/RUGNUX_FORMATS.md, Module geometry), told by
// its contents, never its name:
//   CrystFEL    a text file with panel definitions (a line with <panel>/min_fs)
//   NXmx        an HDF5 file with two or more NXdetector_module groups
//   Placement   a JSON object with "module_placement"
enum class ModuleGeometryKind { None, CrystFEL, NXmx, Placement };

ModuleGeometryKind ModuleGeometryKindOf(const std::string &path);

// True for a geometry file that holds no images: among the files of one dataset it is their geometry. An
// NXmx master with its images is not - it is a dataset, though its modules can be used as a geometry too.
bool HoldsModuleGeometryOnly(const std::string &path);

// True for an HDF5 file with an NXmx detector group: it is read by what it states, and a CrystFEL geometry
// only places its modules. Any other HDF5 file given with a CrystFEL geometry is read as that lays it out.
bool HoldsNXmxDetector(const std::string &path);

// The modules a CrystFEL or NXmx geometry file gives the image of `experiment`: a .geom's panels are laid
// relative to the experiment's beam centre, an NXmx file's modules with its pixel size and orientation.
DetectorModules ReadModuleGeometry(const std::string &path, ModuleGeometryKind kind,
                                   const DiffractionExperiment &experiment);
