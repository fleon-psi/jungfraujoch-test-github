// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "NXmxModules.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <map>
#include <set>

#include "../common/JFJochException.h"
#include "../common/JFJochMath.h"
#include "../common/Logger.h"

namespace {

// A translation dataset as a vector in pixels of the internal frame (x = column, y = row, z = beam).
Coord ReadTranslation_px(HDF5Object &file, const std::string &path, double pixel_size_m, const RotMatrix &delta) {
    HDF5DataSet ds(file, path);
    std::vector<double> value;
    ds.ReadVector(value);
    const auto vec = ds.ReadAttrVec("vector");
    if (value.empty() || vec.size() != 3)
        throw JFJochException(JFJochExceptionCategory::HDF5, path + ": not a translation");
    const double scale = ds.AttrExists("units") ? NXmxLengthUnit_m(ds.ReadAttrStr("units"), path) : 1.0;
    const double len_px = value[0] * scale / pixel_size_m;
    // McStas -> internal is a half turn about z; the discrete image orientation is undone after it.
    const Coord mcstas(static_cast<float>(-vec[0]), static_cast<float>(-vec[1]), static_cast<float>(vec[2]));
    return delta.transpose() * (static_cast<float>(len_px) * mcstas);
}

Coord ReadCoord(const std::vector<double> &v) {
    return {static_cast<float>(v[0]), static_cast<float>(v[1]), static_cast<float>(v[2])};
}

double LengthUnit_m(HDF5DataSet &ds, const std::string &attr, const std::string &path) {
    return ds.AttrExists(attr) ? NXmxLengthUnit_m(ds.ReadAttrStr(attr), path) : 1.0;
}

// Where a transformation moves what depends on it, in metres (McStas): its offset, and for a translation
// its value along its vector too. A rotation's turn is not taken.
Coord TranslationPart_m(HDF5DataSet &ds, const std::string &path, bool with_value) {
    Coord t(0, 0, 0);
    if (ds.AttrExists("offset"))
        t += ReadCoord(ds.ReadAttrVec("offset")) * static_cast<float>(LengthUnit_m(ds, "offset_units", path));
    if (with_value && ds.AttrExists("transformation_type") && ds.ReadAttrStr("transformation_type") == "translation") {
        std::vector<double> value;
        ds.ReadVector(value);
        t += ReadCoord(ds.ReadAttrVec("vector")) * static_cast<float>(value[0] * LengthUnit_m(ds, "units", path));
    }
    return t;
}

// A position or a direction in the frame a chain of transformations is stated in, in metres. Double, as the
// positions of two modules are subtracted: in single precision that leaves 1e-4 px of a module 0.2 m away.
using Vec = std::array<double, 3>;

Vec operator+(const Vec &a, const Vec &b) { return {a[0] + b[0], a[1] + b[1], a[2] + b[2]}; }
Vec operator-(const Vec &a, const Vec &b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }
Vec operator*(double s, const Vec &a) { return {s * a[0], s * a[1], s * a[2]}; }
double Dot(const Vec &a, const Vec &b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
Vec Cross(const Vec &a, const Vec &b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
Vec Unit(const Vec &a) { return (1.0 / std::sqrt(Dot(a, a))) * a; }

Vec ReadAttrVec3(HDF5DataSet &ds, const std::string &attr, const std::string &path) {
    const auto v = ds.ReadAttrVec(attr);
    if (v.size() != 3)
        throw JFJochException(JFJochExceptionCategory::HDF5, path + ": " + attr + " is not a vector of three");
    return {v[0], v[1], v[2]};
}

// The value of a transformation; the first, where it is stated per image.
double ReadValue(HDF5DataSet &ds, const std::string &path) {
    std::vector<double> value;
    ds.ReadVector(value);
    if (value.empty())
        throw JFJochException(JFJochExceptionCategory::HDF5, path + ": no value");
    return value[0];
}

// v turned by angle_rad about axis (unit length), right-handed.
Vec Rotate(const Vec &v, const Vec &axis, double angle_rad) {
    const double c = std::cos(angle_rad), s = std::sin(angle_rad);
    return c * v + s * Cross(axis, v) + ((1.0 - c) * Dot(axis, v)) * axis;
}

// The offset of a transformation, in metres. Its unit is offset_units; a file that states none means the
// unit of the translation itself (some Diamond masters), and metres on a rotation.
Vec ReadOffset_m(HDF5DataSet &ds, const std::string &path, bool translation) {
    if (!ds.AttrExists("offset"))
        return {0, 0, 0};
    const bool own_unit = ds.AttrExists("offset_units");
    return ((own_unit || translation) ? LengthUnit_m(ds, own_unit ? "offset_units" : "units", path) : 1.0)
           * ReadAttrVec3(ds, "offset", path);
}

// A module's pixel (0, 0) and its steps along the fast and slow axes, in metres.
struct ModulePose {
    Vec origin, fast, slow;
};

// One transformation of a chain applied to what depends on it, x' = R x + t: R the turn by its value about
// its vector (a rotation), t its value along its vector (a translation) plus its offset. An axis of
// neither type moves by its offset only. Returns the transformation this one depends on.
std::string ApplyTransformation(HDF5Object &file, const std::string &path, ModulePose &pose) {
    HDF5DataSet axis(file, path);
    const std::string type = axis.AttrExists("transformation_type") ? axis.ReadAttrStr("transformation_type") : "";
    Vec t = ReadOffset_m(axis, path, type == "translation");
    if (type == "translation")
        t = t + (ReadValue(axis, path) * LengthUnit_m(axis, "units", path)) * ReadAttrVec3(axis, "vector", path);
    else if (type == "rotation" && ReadValue(axis, path) != 0.0) {
        // NXmx states a rotation in degrees unless it says otherwise.
        const std::string units = axis.AttrExists("units") ? axis.ReadAttrStr("units") : "";
        const bool radians = (units == "rad") || (units == "radian") || (units == "radians");
        const double angle_rad = ReadValue(axis, path) * (radians ? 1.0 : PI / 180.0);
        const Vec v = Unit(ReadAttrVec3(axis, "vector", path));
        pose = {Rotate(pose.origin, v, angle_rad), Rotate(pose.fast, v, angle_rad), Rotate(pose.slow, v, angle_rad)};
    }
    pose.origin = pose.origin + t;
    return NXmxDependsOn(axis, path);
}

// Where the file puts a module, in the frame its chain of transformations ends in (the laboratory, for a
// complete chain): the pixel directions' own offset and steps, then every transformation the fast pixel
// direction depends on, outwards - as dxtbx places a panel.
ModulePose ReadModulePose(HDF5Object &file, const std::string &base) {
    const std::string fast_path = base + "fast_pixel_direction", slow_path = base + "slow_pixel_direction";
    HDF5DataSet fast(file, fast_path);
    HDF5DataSet slow(file, slow_path);
    ModulePose pose{
            ReadOffset_m(fast, fast_path, true),
            (ReadValue(fast, fast_path) * LengthUnit_m(fast, "units", fast_path)) * ReadAttrVec3(fast, "vector", fast_path),
            (ReadValue(slow, slow_path) * LengthUnit_m(slow, "units", slow_path)) * ReadAttrVec3(slow, "vector", slow_path)};
    std::set<std::string> seen;
    std::string node = NXmxDependsOn(fast, fast_path);
    while (!node.empty() && file.IsDataSet(node) && seen.insert(node).second)
        node = ApplyTransformation(file, node, pose);
    return pose;
}

// What module_offset of a module depends on; empty where the module has none, or its pixel directions do
// not depend on it.
std::string ModuleOffsetParent(HDF5Object &file, const std::string &base) {
    if (!file.IsDataSet(base + "module_offset"))
        return "";
    HDF5DataSet fast(file, base + "fast_pixel_direction");
    HDF5DataSet slow(file, base + "slow_pixel_direction");
    if (NXmxDependsOn(fast, base + "fast_pixel_direction") != base + "module_offset"
        || NXmxDependsOn(slow, base + "slow_pixel_direction") != base + "module_offset")
        return "";
    HDF5DataSet offset(file, base + "module_offset");
    const std::string parent = NXmxDependsOn(offset, base + "module_offset");
    return parent.empty() ? "." : parent;
}

// A name as (text, number at its end): module_2 sorts before module_10.
std::pair<std::string, int64_t> NameAndIndex(const std::string &name) {
    size_t digits = 0;
    while (digits < name.size() && digits < 9 && std::isdigit(static_cast<unsigned char>(name[name.size() - 1 - digits])))
        digits++;
    return {name.substr(0, name.size() - digits), digits > 0 ? std::stoll(name.substr(name.size() - digits)) : -1};
}

}  // namespace

std::string NXmxDependsOn(HDF5DataSet &ds, const std::string &path) {
    const std::string next = ds.AttrExists("depends_on") ? ds.ReadAttrStr("depends_on") : "";
    if (next.empty() || next == ".")
        return "";
    return next[0] == '/' ? next : path.substr(0, path.rfind('/') + 1) + next;
}

double NXmxLengthUnit_m(const std::string &units, const std::string &name) {
    static const std::map<std::string, double> factors = {
            {"", 1.0}, {"m", 1.0}, {"metre", 1.0}, {"meter", 1.0},
            {"mm", 1e-3}, {"millimetre", 1e-3}, {"millimeter", 1e-3},
            // Micro sign and Greek mu, as UTF-8 bytes (a literal would be in the compiler's code page on MSVC)
            {"um", 1e-6}, {"\xc2\xb5m", 1e-6}, {"\xce\xbcm", 1e-6}, {"micron", 1e-6}, {"microns", 1e-6},
            {"micrometre", 1e-6}, {"micrometer", 1e-6}};
    const auto it = factors.find(units);
    if (it == factors.end())
        throw JFJochException(JFJochExceptionCategory::HDF5, name + ": unknown length unit " + units);
    return it->second;
}

NXmxModuleGeometry ReadNXmxModuleGeometry(HDF5Object &file) {
    // The module is found by what it holds, not by its name: this system calls it "module", dxtbx names it
    // after its panel.
    const std::string detector = "/entry/instrument/detector/";
    std::string base;
    for (const auto &name: file.FindLeafs(detector)) {
        if (file.IsDataSet(detector + name + "/fast_pixel_direction")) {
            base = detector + name + "/";
            break;
        }
    }
    if (base.empty())
        throw JFJochException(JFJochExceptionCategory::HDF5,
                              "No beam_center_x/y, distance or x_pixel_size, and no detector module to derive them from");

    HDF5DataSet fast(file, base + "fast_pixel_direction");
    HDF5DataSet slow(file, base + "slow_pixel_direction");
    const Coord f = ReadCoord(fast.ReadAttrVec("vector")).Normalize();
    const Coord s = ReadCoord(slow.ReadAttrVec("vector")).Normalize();
    std::vector<double> pixel;
    fast.ReadVector(pixel);
    const auto pixel_size_m = static_cast<float>(pixel[0] * LengthUnit_m(fast, "units", base));

    // Pixel (0, 0) of the module: the pixel direction's own offset, then the chain it depends on.
    Coord p = TranslationPart_m(fast, base, false);
    std::string node = NXmxDependsOn(fast, base + "fast_pixel_direction");
    std::set<std::string> seen;
    while (!node.empty() && file.IsDataSet(node) && seen.insert(node).second) {
        HDF5DataSet t(file, node);
        p += TranslationPart_m(t, node, true);
        node = NXmxDependsOn(t, node);
    }

    // The beam runs along +z from the sample at the origin and meets the module plane at b.
    const Coord n = (f % s).Normalize();
    const float d = p * n;
    const Coord b(0, 0, d / n.z);
    const auto origin = file.ReadVector<int64_t>(base + "data_origin");
    return {
            .beam_x_pxl = static_cast<float>(origin[1]) + ((b - p) * f) / pixel_size_m,
            .beam_y_pxl = static_cast<float>(origin[0]) + ((b - p) * s) / pixel_size_m,
            .distance_m = std::fabs(d),
            .pixel_size_m = pixel_size_m
    };
}

std::string NXmxModuleGroup(HDF5Object &file, size_t n) {
    // The index is written zero-padded to the width of the last one (module_00 ... module_15); the width is
    // the one module 0 has.
    for (size_t digits = 1; digits <= 3; digits++) {
        const std::string first = "/entry/instrument/detector/module_" + std::string(digits - 1, '0') + "0/";
        if (file.Exists(first + "data_origin")) {
            std::string index = std::to_string(n);
            if (index.size() < digits)
                index.insert(0, digits - index.size(), '0');
            const std::string base = "/entry/instrument/detector/module_" + index + "/";
            return file.Exists(base + "data_origin") ? base : "";
        }
    }
    return "";
}

std::vector<std::string> NXmxModuleGroups(HDF5Object &file) {
    const std::string detector = "/entry/instrument/detector/";
    if (!file.Exists(detector))
        return {};
    std::vector<std::string> names;
    for (const auto &name: file.FindLeafs(detector)) {
        const std::string base = detector + name + "/";
        if (file.IsDataSet(base + "data_origin") && file.IsDataSet(base + "data_size")
            && file.IsDataSet(base + "fast_pixel_direction") && file.IsDataSet(base + "slow_pixel_direction"))
            names.push_back(name);
    }
    if (names.size() < 2)
        return names.empty() ? names : std::vector<std::string>{detector + names[0] + "/"};

    // A module whose pixels hold another module's is the whole image, stated beside its modules (this
    // system's masters did so up to 1.0.0-rc.181): not one of them.
    std::vector<std::vector<int64_t>> origin, size;
    for (const auto &name: names) {
        origin.push_back(file.ReadVector<int64_t>(detector + name + "/data_origin"));
        size.push_back(file.ReadVector<int64_t>(detector + name + "/data_size"));
    }
    std::vector<std::string> modules;
    for (size_t i = 0; i < names.size(); i++) {
        bool holds_another = false;
        for (size_t j = 0; j < names.size(); j++) {
            bool inside = (j != i) && (origin[i].size() == origin[j].size()) && (size[i] != size[j]);
            for (size_t d = 0; inside && d < origin[i].size(); d++)
                inside = origin[j][d] >= origin[i][d] && origin[j][d] + size[j][d] <= origin[i][d] + size[i][d];
            holds_another = holds_another || inside;
        }
        if (!holds_another)
            modules.push_back(names[i]);
    }
    std::sort(modules.begin(), modules.end(), [](const std::string &a, const std::string &b) {
        return NameAndIndex(a) < NameAndIndex(b);
    });
    for (auto &name: modules)
        name = detector + name + "/";
    return modules;
}

DetectorModules ReadNXmxModules(HDF5Object &file, double pixel_size_m, const DetectorOrientation &orientation,
                                double *out_of_plane_px) {
    if (out_of_plane_px)
        *out_of_plane_px = 0;
    const auto groups = NXmxModuleGroups(file);
    if (groups.size() < 2)
        return {};

    // Where every module has a module_offset its pixel directions depend on, and all of these depend on one
    // transformation, that transformation is the detector's origin (NXmx: module_offset is "relative to the
    // detector origin") and the image's pixel (0, 0) is there: what this system writes. Anything else states
    // each module by its own chain of transformations; then the first module is where the image has it and
    // the others lie where their chains put them from it.
    std::set<std::string> offset_parents;
    for (const auto &base: groups)
        offset_parents.insert(ModuleOffsetParent(file, base));
    const bool from_detector_origin = offset_parents.size() == 1 && !offset_parents.begin()->empty();

    const RotMatrix delta = orientation.Matrix();
    ModulePose first{};
    double off_plane_px = 0;
    std::vector<DetectorModule> out;
    for (const auto &base: groups) {
        const auto origin = file.ReadVector<int64_t>(base + "data_origin");
        const auto size = file.ReadVector<int64_t>(base + "data_size");
        if (origin.size() != 2 || size.size() != 2)
            throw JFJochException(JFJochExceptionCategory::HDF5, base + ": only two-dimensional modules are read");
        DetectorModule m;
        m.y0 = origin[0];
        m.x0 = origin[1];
        m.height = size[0];
        m.width = size[1];
        const auto w = static_cast<double>(m.width), h = static_cast<double>(m.height);
        if (from_detector_origin) {
            const Coord o = ReadTranslation_px(file, base + "module_offset", pixel_size_m, delta);
            const Coord f = ReadTranslation_px(file, base + "fast_pixel_direction", pixel_size_m, delta);
            const Coord s = ReadTranslation_px(file, base + "slow_pixel_direction", pixel_size_m, delta);
            m.ox = o.x;
            m.oy = o.y;
            m.fx = f.x;
            m.fy = f.y;
            m.sx = s.x;
            m.sy = s.y;
            off_plane_px = std::max({off_plane_px, std::fabs(static_cast<double>(o.z)), std::fabs(o.z + w * f.z),
                                     std::fabs(o.z + h * s.z), std::fabs(o.z + w * f.z + h * s.z)});
        } else {
            const ModulePose pose = ReadModulePose(file, base);
            if (out.empty())
                first = pose;
            // The plane is the first module's, with its fast and slow axes as x and y: the image's own
            // axes on that module, whichever way the file's frame is turned.
            const Vec ex = Unit(first.fast), ey = Unit(first.slow), normal = Cross(ex, ey);
            const Vec d = (1.0 / pixel_size_m) * (pose.origin - first.origin);
            const Vec f = (1.0 / pixel_size_m) * pose.fast, s = (1.0 / pixel_size_m) * pose.slow;
            m.ox = static_cast<double>(out.empty() ? m.x0 : out[0].x0) + Dot(d, ex);
            m.oy = static_cast<double>(out.empty() ? m.y0 : out[0].y0) + Dot(d, ey);
            m.fx = Dot(f, ex);
            m.fy = Dot(f, ey);
            m.sx = Dot(s, ex);
            m.sy = Dot(s, ey);
            for (const Vec &corner: {d, d + w * f, d + h * s, d + w * f + h * s})
                off_plane_px = std::max(off_plane_px, std::fabs(Dot(corner, normal)));
        }
        // The readout axes, where the writer says (writer/NXmxModules.cpp); else the module's own array.
        if (file.Exists(base + "readout_fast_axis") && file.Exists(base + "readout_slow_axis")) {
            m.fast = DirectionFromName(file.GetString(base + "readout_fast_axis"));
            m.slow = DirectionFromName(file.GetString(base + "readout_slow_axis"));
        }
        out.push_back(m);
    }
    // The module table is one plane. A module standing off it is taken where it drops onto the plane square
    // to it, which keeps every in-plane distance the file states and loses the height.
    if (off_plane_px > 1e-3)
        Logger("HDF5Reader").Warning("The detector modules the file states are not on one plane: a module stands up "
                                     "to {:.2f} px ({:.3f} mm) off it. Modules are placed on one plane only, each "
                                     "where it projects onto that plane; a reflection on such a module is off by "
                                     "up to that distance times the tangent of its scattering angle",
                                     off_plane_px, off_plane_px * pixel_size_m * 1e3);
    if (out_of_plane_px)
        *out_of_plane_px = off_plane_px;
    return DetectorModules(out);
}
