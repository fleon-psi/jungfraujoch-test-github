// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "../common/DetectorModules.h"
#include "../common/DetectorOrientation.h"
#include "../writer/HDF5Objects.h"

// Metres per one `units`, a length unit as NXmx states it ("m", "mm", "um", "microns", ...). No unit means
// metres - what every DECTRIS master and everything this system writes means by one. A unit not recognised is
// refused rather than guessed at: read as metres, a length in millimetres is a silent factor of a thousand.
double NXmxLengthUnit_m(const std::string &units, const std::string &name);

// The transformation the dataset at `path` depends on, by its depends_on attribute: an absolute path, or a
// name in the group of the dataset that states it. Empty at the end of a chain (".", or nothing stated).
std::string NXmxDependsOn(HDF5DataSet &ds, const std::string &path);

// The geometry the file's first NXdetector_module states, square to the beam: where the beam (+z from the
// sample) meets the module plane, in pixels of the image (the module's data_origin added), the distance from
// the sample to that plane, and the pixel size along the fast direction. NXmx makes beam_center_x/y, distance
// and x_pixel_size optional, the module geometry being what places the detector; a file that leaves them out
// is read from here. Rotations in the chain are not taken, as ReadDetectorRotationChain in
// HDF5MetadataSource.cpp reads them separately. Throws when the file has no module.
struct NXmxModuleGeometry {
    float beam_x_pxl;
    float beam_y_pxl;
    float distance_m;
    float pixel_size_m;
};
NXmxModuleGeometry ReadNXmxModuleGeometry(HDF5Object &file);

// The group of module n, "/entry/instrument/detector/module_<n>/" with n padded as the file pads it
// (module_3 or module_03), or empty when the file has no such module.
std::string NXmxModuleGroup(HDF5Object &file, size_t n);

// The NXdetector_module groups of /entry/instrument/detector/, each as its path with the closing slash. A
// group is a module by what it holds - data_origin, data_size and the two pixel directions - whatever it is
// called: this system writes module_0, module_1, ..., dxtbx names a module after its panel. In the order of
// the names, a number at the end of a name counted as a number, which is the order of the panels.
std::vector<std::string> NXmxModuleGroups(HDF5Object &file);

// The modules an NXmx file states, each a panel of the image placed on the one plane of the detector.
// Fewer than two NXdetector_module groups: none, the image is one panel.
//
// A file written as WriteNXmxModules (writer/NXmxModules.h) writes it states each module by a module_offset
// from the detector's origin, which is the image's pixel (0, 0). Any other file (dxtbx and what follows it)
// places each module by the chain of transformations its fast_pixel_direction depends on - translations
// and rotations with their offsets and units, to any depth, by absolute path or by name within the group.
// These chains say where the modules are from one another, which is all that is taken from them: the first
// module is where the image has it, with the image's axes along its fast and slow directions, and the others
// are placed from it. Where the beam meets the detector stays what the file's beam centre and distance
// (or the user's) say, in the pixels of that first module.
//
// The table is one plane. A module the file puts off the plane (of the first module, or of the detector
// origin) is taken where it projects onto it, square to the plane, with a warning that names the distance;
// out_of_plane_px, where given, receives that distance (the farthest module corner; 0 for a flat detector).
DetectorModules ReadNXmxModules(HDF5Object &file, double pixel_size_m, const DetectorOrientation &orientation,
                                double *out_of_plane_px = nullptr);
