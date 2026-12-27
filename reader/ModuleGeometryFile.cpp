// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "ModuleGeometryFile.h"

#include <filesystem>
#include <fstream>
#include <mutex>
#include <sstream>

#include "CrystFELGeometry.h"
#include "NXmxModules.h"
#include "../common/JFJochException.h"
#include "../writer/HDF5Objects.h"

namespace {
    const std::string NXMX_DETECTOR = "/entry/instrument/detector";

    // Whether the file is HDF5 at all, asked without HDF5 printing its error stack. Under hdf5_mutex.
    bool IsHDF5(const std::string &path) {
        htri_t r = -1;
        H5E_BEGIN_TRY {
            r = H5Fis_accessible(path.c_str(), H5P_DEFAULT);
        } H5E_END_TRY
        return r > 0;
    }

    // A text file's kind, from its start: geometry files are small, and an image file is not read through.
    ModuleGeometryKind TextKind(const std::string &path) {
        std::ifstream in(path, std::ios::binary);
        std::string text(1 << 16, '\0');
        in.read(text.data(), static_cast<std::streamsize>(text.size()));
        text.resize(static_cast<size_t>(in.gcount()));
        if (text.find('\0') != std::string::npos)
            return ModuleGeometryKind::None;   // binary
        const size_t first = text.find_first_not_of(" \t\r\n");
        if (first != std::string::npos && text[first] == '{')
            return text.find("\"module_placement\"") != std::string::npos ? ModuleGeometryKind::Placement
                                                                          : ModuleGeometryKind::None;
        std::istringstream lines(text);
        for (std::string line; std::getline(lines, line);) {
            line = line.substr(0, line.find(';'));   // a comment
            if (line.find("/min_fs") != std::string::npos && line.find('=') != std::string::npos)
                return ModuleGeometryKind::CrystFEL;
        }
        return ModuleGeometryKind::None;
    }
}

ModuleGeometryKind ModuleGeometryKindOf(const std::string &path) {
    try {
        if (!std::filesystem::is_regular_file(path))
            return ModuleGeometryKind::None;
        {
            std::unique_lock ul(hdf5_mutex);
            if (IsHDF5(path)) {
                HDF5ReadOnlyFile file(path);
                return file.Exists(NXMX_DETECTOR) && NXmxModuleGroups(file).size() >= 2 ? ModuleGeometryKind::NXmx
                                                                                         : ModuleGeometryKind::None;
            }
        }
        return TextKind(path);
    } catch (...) {
        return ModuleGeometryKind::None;
    }
}

bool HoldsModuleGeometryOnly(const std::string &path) {
    const ModuleGeometryKind kind = ModuleGeometryKindOf(path);
    if (kind != ModuleGeometryKind::NXmx)
        return kind != ModuleGeometryKind::None;
    std::unique_lock ul(hdf5_mutex);
    HDF5ReadOnlyFile file(path);
    return !file.Exists("/entry/data");
}

bool HoldsNXmxDetector(const std::string &path) {
    try {
        if (!std::filesystem::is_regular_file(path))
            return false;
        std::unique_lock ul(hdf5_mutex);
        if (!IsHDF5(path))
            return false;
        HDF5ReadOnlyFile file(path);
        return file.Exists(NXMX_DETECTOR);
    } catch (...) {
        return false;
    }
}

DetectorModules ReadModuleGeometry(const std::string &path, ModuleGeometryKind kind,
                                   const DiffractionExperiment &experiment) {
    if (kind == ModuleGeometryKind::CrystFEL) {
        std::vector<std::string> ignored;
        return crystfel::ModulesOnImage(crystfel::Read(path, ignored), experiment.GetBeamX_pxl(),
                                        experiment.GetBeamY_pxl());
    }
    if (kind == ModuleGeometryKind::NXmx) {
        std::unique_lock ul(hdf5_mutex);
        HDF5ReadOnlyFile file(path);
        return ReadNXmxModules(file, experiment.GetPixelSize_mm() / 1000.0,
                               experiment.GetDiffractionGeometry().GetOrientation());
    }
    throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                          "Not a CrystFEL or NXmx module geometry: " + path);
}
