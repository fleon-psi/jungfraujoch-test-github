// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <map>
#include <set>
#include <type_traits>

#include "HDF5MetadataSource.h"
#include "NXmxModules.h"
#include "spdlog/fmt/fmt.h"
#include "../image_analysis/bragg_integration/CalcISigma.h"
#include "../image_analysis/spot_finding/SpotUtils.h"
#include "../common/GridScanSettings.h"
#include "../common/JFJochMath.h"
#include "../common/Logger.h"
#include "../common/ROIDefinition.h"

// A McStas direction in the internal frame. The two differ by a 180 degree turn about z, which is a
// rotation and not a mirror - so an axis carried through it turns the same way by the same angle.
static Coord McStasToInternal(const std::vector<double> &v) {
    return {static_cast<float>(-v[0]), static_cast<float>(-v[1]), static_cast<float>(v[2])};
}

// The image orientation the file itself states, in its NXdetector_module pixel directions. NXmx gives
// those in the McStas frame.
//
// Only an exact match against one of the eight discrete orientations is taken. Anything else is a
// continuous rotation of the detector in its own plane, which belongs in rot1/rot2/rot3 and cannot be
// separated from the tilt by looking at the module alone - so it is left as it is rather than
// approximated. Every real file examined here is exactly discrete.
static std::optional<DetectorOrientation> ReadModuleOrientation(HDF5Object *file, const std::string &base) {
    if (!file->IsDataSet(base + "fast_pixel_direction") || !file->IsDataSet(base + "slow_pixel_direction"))
        return {};

    HDF5DataSet fast_dataset(*file, base + "fast_pixel_direction");
    HDF5DataSet slow_dataset(*file, base + "slow_pixel_direction");
    if (!fast_dataset.AttrExists("vector") || !slow_dataset.AttrExists("vector"))
        return {};

    const auto f = fast_dataset.ReadAttrVec("vector");
    const auto s = slow_dataset.ReadAttrVec("vector");
    if ((f.size() != 3) || (s.size() != 3))
        return {};

    return DetectorOrientation::Match(McStasToInternal(f), McStasToInternal(s));
}

// Where the detector stands, from the chain of transformations the file says it depends on.
//
// NXmx has no field for a detector swung out on a 2theta arm. It states the detector's position as a
// depends_on chain and the arm is one rotation in that chain, so following the chain is the only way
// to find it: "two_theta" is one beamline's name for that dataset and the next spells it otherwise.
//
// Only the rotations are taken, composed from the detector outwards. Each transformation states its
// vector in the frame of the one it depends on, so the product is the rotation that carries a
// detector square to the beam to where this one stands. The translations in the chain are the
// detector distance and the beam centre, which the file states separately in that square-on frame -
// the arm turns the detector about the sample and moves neither, and a Diamond master writes the same
// beam_center_x/y for a swung sweep as for the square-on one beside it. Nothing comes back when no
// rotation in the chain turns, which is every detector square to the beam.
static std::optional<RotMatrix> ReadDetectorRotationChain(HDF5Object *file) {
    std::string node = file->GetString("/entry/instrument/detector/depends_on");
    if (!node.empty() && node != "." && node[0] != '/')
        node = "/entry/instrument/detector/" + node;   // a name within the detector's group
    if (node.empty() && file->IsDataSet("/entry/instrument/detector/module/module_offset")) {
        HDF5DataSet module_offset(*file, "/entry/instrument/detector/module/module_offset");
        node = NXmxDependsOn(module_offset, "/entry/instrument/detector/module/module_offset");
    }

    // A file this system wrote states its PONI angles in the chain as well, and they are read from
    // these three paths just before this is called. Taking them here too would apply the tilt twice.
    static const std::set<std::string> poni_angles = {"/entry/instrument/detector/transformations/rot1",
                                                      "/entry/instrument/detector/transformations/rot2",
                                                      "/entry/instrument/detector/transformations/rot3"};

    RotMatrix chain;
    bool turns = false;
    std::set<std::string> seen;
    while ((node != ".") && !node.empty() && file->IsDataSet(node) && seen.insert(node).second) {
        HDF5DataSet axis(*file, node);
        const std::string current = node;
        node = NXmxDependsOn(axis, current);

        if (poni_angles.contains(current) || !axis.AttrExists("transformation_type") || !axis.AttrExists("vector")
                || (axis.ReadAttrStr("transformation_type") != "rotation"))
            continue;

        std::vector<double> value;
        axis.ReadVector(value);
        const auto vec = axis.ReadAttrVec("vector");
        if (value.empty() || (value[0] == 0.0) || (vec.size() != 3))
            continue;

        // NXmx states a rotation in degrees unless it says otherwise.
        const bool radians = axis.AttrExists("units") && (axis.ReadAttrStr("units") == "rad");
        const auto angle_rad = static_cast<float>(radians ? value[0] : value[0] * PI / 180.0);
        chain = RotMatrix(angle_rad, McStasToInternal(vec)) * chain;
        turns = true;
    }

    // The pre-NXmx DECTRIS layout states the arm only as an angle, /entry/instrument/detector/goniometer/two_theta
    // (or its _start), with no transformation chain and no direction. Taken about the direction the same layout's
    // spindle is assumed to turn about (see the legacy goniometer below), as the CBF, SMV and MarCCD readers take a
    // header's two-theta: dropped, the detector is placed square-on and nothing indexes.
    if (!turns) {
        std::vector<double> two_theta =
                file->ReadOptVector<double>("/entry/instrument/detector/goniometer/two_theta");
        if (two_theta.empty())
            two_theta = file->ReadOptVector<double>("/entry/instrument/detector/goniometer/two_theta_start");
        if (!two_theta.empty() && two_theta[0] != 0.0) {
            Logger("HDF5Reader").Warning("The detector two-theta {:.3f} deg is stated without a direction (pre-NXmx "
                                         "layout); assuming it turns about (-1,0,0), the spindle direction this "
                                         "layout is read with", two_theta[0]);
            return RotMatrix(static_cast<float>(two_theta[0] * PI / 180.0), Coord(-1.0f, 0.0f, 0.0f));
        }
        return {};
    }
    return chain;
}


inline std::pair<gemmi::CrystalSystem, char> parse_bravais_lattice(const std::string &val) {
    if (val.empty())
        return {gemmi::CrystalSystem::Triclinic, 'P'};

    if (val.size() != 2)
        throw JFJochException(JFJochExceptionCategory::HDF5, "Wrong Bravais lattice encoding");

    gemmi::CrystalSystem cs;
    char centering = val[1];
    std::set<char> allowed_centering;

    switch (val[0]) {
        case 'a':
            cs = gemmi::CrystalSystem::Triclinic;
            allowed_centering = {'P'};
            break;
        case 'm':
            cs = gemmi::CrystalSystem::Monoclinic;
            allowed_centering = {'P', 'A', 'B', 'C'};
            break;
        case 'o':
            cs = gemmi::CrystalSystem::Orthorhombic;
            allowed_centering = {'P', 'A', 'B', 'C', 'I', 'F'};
            break;
        case 't':
            cs = gemmi::CrystalSystem::Tetragonal;
            allowed_centering = {'P', 'I'};
            break;
        case 'h':
            if (centering == 'P')
                cs = gemmi::CrystalSystem::Hexagonal;
            else if (centering == 'R')
                cs = gemmi::CrystalSystem::Trigonal;
            allowed_centering = {'P', 'R'};
            break;
        case 'c':
            cs = gemmi::CrystalSystem::Cubic;
            allowed_centering = {'P', 'F', 'I'};
            break;
        default:
            // allowed_centering is empty and exception will be always thrown
            break;
    }

    if (!allowed_centering.contains(centering))
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid, "Invalid lattice encoding " + val);

    return {cs, centering};
}

// [image, y, x], or [image, channel, y, x] as the DECTRIS "hdf5 nexus v2024.2 nxmx" format writes it
std::vector<hsize_t> GetDimension(HDF5Object &object, const std::string &path) {
    const auto dim = object.GetDimension(path);
    if (dim.size() != 3 && dim.size() != 4)
        throw JFJochException(JFJochExceptionCategory::HDF5, "Wrong dimension of " + path);
    return dim;
}

std::vector<HDF5VirtualDatasetMapping> ReadVDSImageMappings(HDF5Object &file,
                                                            const std::string &dataset_name) {
    HDF5DataSet dataset(file, dataset_name);
    HDF5Dcpl dcpl(dataset);
    auto mappings = dcpl.GetVirtualMappings();

    if (mappings.empty())
        throw JFJochException(JFJochExceptionCategory::HDF5,
                              dataset_name + " is not a virtual dataset");

    for (const auto &mapping: mappings) {
        if (mapping.dataset.empty())
            throw JFJochException(JFJochExceptionCategory::HDF5,
                                  "VDS mapping has empty source dataset name");
        if (mapping.virtual_start.size() != 3 && mapping.virtual_start.size() != 4)
            throw JFJochException(JFJochExceptionCategory::HDF5,
                                  "Only 3D or 4D image VDS mappings are supported");
    }

    return mappings;
}

std::string ResolveRelativeToMaster(const std::string &directory,
                                    const std::string &filename) {
    std::filesystem::path path(filename);
    if (path.is_absolute() || directory.empty())
        return filename;

    return (std::filesystem::path(directory) / path).string();
}

// A length in NXmx says which unit it is in, and a master written outside the DECTRIS toolchain
// uses that freedom: a Diamond-written one states pixel size, sensor thickness and detector
// distance in millimetres, which is correct NXmx. Reading those as metres is not a failure but a
// silent factor of a thousand, so the unit is read rather than assumed. An undeclared unit means
// metres - what every DECTRIS master and everything this system writes means by one. An unknown
// unit is refused rather than guessed at, for the same reason.
float LengthUnitFactor(HDF5DataSet &dataset, const std::string &name) {
    if (!dataset.AttrExists("units"))
        return 1.0f;
    return static_cast<float>(NXmxLengthUnit_m(dataset.ReadAttrStr("units"), name));
}

// The sample temperature, in K. NXmx states its unit; an undeclared one means K, as every DECTRIS master
// and everything this system writes means by it. A temperature in Celsius is converted; one in a unit not
// recognised is not read, the temperature being a record of the experiment rather than an input to it.
std::optional<float> ReadSampleTemperature_K(HDF5Object &file) {
    const std::string name = "/entry/sample/temperature";
    if (!file.Exists(name))
        return std::nullopt;
    HDF5DataSet dataset(file, name);
    const float t = dataset.ReadScalar<float>();
    const std::string units = dataset.AttrExists("units") ? dataset.ReadAttrStr("units") : "K";
    if (units == "K" || units == "kelvin")
        return t;
    if (units == "C" || units == "degC" || units == "celsius")
        return t + 273.15f;
    Logger("HDF5Reader").Warning("{}: unknown temperature unit {}, not read", name, units);
    return std::nullopt;
}

float ReadLength_m(HDF5Object &file, const std::string &name) {
    HDF5DataSet dataset(file, name);
    return dataset.ReadScalar<float>() * LengthUnitFactor(dataset, name);
}

// The same value under different names. DECTRIS Eiger firmware 1.x writes detector_distance where
// NXmx says distance, and a file from that era is still what a repository hands you; a Diamond
// master puts the distance one level up, in NXinstrument rather than in NXdetector. The NXmx
// spelling is tried first and the rest are pure fallbacks, which is safe because every current
// Eiger master carries BOTH DECTRIS names (measured on thirteen masters from ten facilities,
// firmware release-2020.2.1 through release-2024.1.1 - all of them write detector_distance and
// countrate_correction_count_cutoff beside the NXmx names). So this can never change what a
// modern file reads. ReadIntWithLegacyFallback below is the same arrangement for saturation_value.
std::optional<float> ReadLengthWithFallback_m(HDF5Object &file, const std::vector<std::string> &names) {
    for (const auto &name: names)
        if (file.Exists(name))
            return ReadLength_m(file, name);
    return std::nullopt;
}

int64_t ReadIntWithLegacyFallback(HDF5Object &file, const std::string &nxmx, const std::string &legacy) {
    if (file.Exists(nxmx))
        return file.GetInt(nxmx);
    if (file.Exists(legacy))
        return file.GetInt(legacy);
    throw JFJochException(JFJochExceptionCategory::HDF5, "Cannot find " + nxmx + " (nor " + legacy + ")");
}

// Where the goniometer axes live. NXmx puts them in /entry/sample/transformations; firmware 1.x put
// them in /entry/sample/goniometer and wrote no transformation_type and no vector on them. Getting
// this one wrong is not a missing value but a WRONG ANSWER: a goniometer is only ever set from this
// group, so a file whose axes are somewhere else is read as stills, silently.
//
// A hybrid file has both: an NXmx transformations group holding one empty subgroup per axis, which
// states the direction and nothing else, beside a legacy goniometer group holding all the angles.
// So present is not the same as usable - transformations is the angle source only if it holds an
// axis dataset, and an axis is always a dataset. Nor is a dataset there an axis unless it says so:
// another hybrid copies the angles into transformations/omega untagged, and an axis read from there
// is skipped as "not a transformation", so the sweep was read as stills beside a legacy group that
// holds the same angles.
std::string GoniometerGroup(HDF5Object &file) {
    if (file.Exists("/entry/sample/transformations")) {
        for (const auto &name: file.FindLeafs("/entry/sample/transformations")) {
            const std::string path = "/entry/sample/transformations/" + name;
            if (file.IsDataSet(path) && HDF5DataSet(file, path).AttrExists("transformation_type"))
                return "/entry/sample/transformations";
        }
    }
    if (file.Exists("/entry/sample/goniometer"))
        return "/entry/sample/goniometer";
    return {};
}

// The tilt of a transmission electron microscope's stage, which turns the sample with no NXmx sample
// chain: the software driving the stage writes /entry/instrument/stage - the angles at the start and the
// end of the collection, the axis, the speed it was set to, and the angle it read back while it turned
// as (time [s], angle [deg]) pairs from the start of the collection. Read as a sweep where the stage
// turned; where the file states no axis, axis_stated is false and the axis is a start in the detector
// plane only, which the rotation first pass replaces by the direction the frames index best.
static std::optional<GoniometerAxis> ReadStageTilt(HDF5Object &file, uint64_t nimages, uint64_t leading_missing,
                                                   bool &axis_stated) {
    const std::string stage = "/entry/instrument/stage/";
    const auto start = file.GetOptFloat(stage + "stage_tx_start");
    const auto end = file.GetOptFloat(stage + "stage_tx_end");
    if (!start || !end || *start == *end || nimages == 0)
        return {};

    Logger logger("HDF5Reader");
    auto axis = file.ReadOptVector<double>(stage + "stage_tx_axis");
    axis_stated = (axis.size() == 3);
    if (!axis_stated) {
        logger.Warning("The stage turned from {:.2f} to {:.2f} deg, but the file states no axis ({}stage_tx_axis): "
                       "the rotation first pass takes it from the frames", *start, *end, stage);
        axis = {-1.0, 0.0, 0.0};
    }

    // The angle turned per image, start to end
    double first = *start;
    double incr = (*end - *start) / static_cast<double>(nimages);
    std::string source = "the start and end angles";

    // A line through the angles read back follows the frames closer: the stage takes a few tenths of a
    // second to get up to speed and to stop, which the start and end angles average into the step
    // (1-2 deg/s sweeps: 0.4 deg rms from the read-back angles, against 0.18 deg for the line). The
    // line's time becomes images through frame_time, which some files state wrong (4x the period):
    // there the two disagree by that factor, and the start and end angles are kept.
    const auto frame_time = file.GetOptFloat("/entry/instrument/detector/frame_time");
    std::vector<double> t, angle;
    if (file.IsDataSet(stage + "stage_tx_record")) {
        try {
            const auto record = HDF5DataSet(file, stage + "stage_tx_record").ReadStrings();
            for (size_t i = 0; i + 1 < record.size(); i += 2) {
                t.push_back(std::stod(record[i]));
                angle.push_back(std::stod(record[i + 1]));
            }
        } catch (const std::exception &e) {
            logger.Warning("{}stage_tx_record cannot be read ({}): the step is taken from the start and end angles",
                           stage, e.what());
            t.clear();
        }
    }
    if (t.size() >= 2 && frame_time && *frame_time > 0) {
        double mt = 0, ma = 0;
        for (size_t i = 0; i < t.size(); i++) {
            mt += t[i];
            ma += angle[i];
        }
        mt /= static_cast<double>(t.size());
        ma /= static_cast<double>(t.size());
        double stt = 0, sta = 0;
        for (size_t i = 0; i < t.size(); i++) {
            stt += (t[i] - mt) * (t[i] - mt);
            sta += (t[i] - mt) * (angle[i] - ma);
        }
        if (stt > 0) {
            const double speed = sta / stt;
            const double fit_incr = speed * *frame_time;
            if (std::fabs(fit_incr - incr) < 0.2 * std::fabs(incr)) {
                first = ma - speed * mt;
                incr = fit_incr;
                source = "a line through the angles the stage read back";
            } else
                logger.Warning("The stage's read-back angles turn {:.3f} deg/s, {:.4f} deg per image at the stated "
                               "frame time of {} s, but its start and end angles say {:.4f} over {} images: the "
                               "step is taken from the latter", speed, fit_incr, *frame_time, incr, nimages);
        }
    }

    if (const auto velocity = file.GetOptFloat(stage + "velocity_data_collection"); velocity && frame_time) {
        const double set_incr = std::fabs(*velocity * *frame_time);
        if (std::fabs(set_incr - std::fabs(incr)) > 0.1 * std::fabs(incr))
            logger.Warning("The stage was set to turn {} deg/s, {:.4f} deg per image at the stated frame time of {} s, "
                           "but turned {:.4f} deg per image (from {}), which is used",
                           *velocity, set_incr, *frame_time, std::fabs(incr), source);
    }
    logger.Info("Rotation from the microscope stage: {:.4f} deg per image from {:.2f} deg, from {}",
                incr, first, source);

    // The axis is stated as XDS's ROTATION_AXIS, about which XDS turns the crystal the other way than
    // Rugnux does about its own (ResultReport's XDS.INP keywords): negated. A sweep that turns backwards
    // is the same rotation about the opposite axis by positive steps.
    Coord rotation_axis = -Coord(axis[0], axis[1], axis[2]);
    first += incr * static_cast<double>(leading_missing);
    if (incr < 0.0) {
        rotation_axis = -rotation_axis;
        first = -first;
        incr = -incr;
    }
    return GoniometerAxis("stage_tx", first, incr, rotation_axis, {});
}

template<class T>
void ReadVector(std::vector<T> &v,
                HDF5Object &file,
                const std::string &dataset_name,
                size_t image0,
                size_t nimages) {
    try {
        auto tmp = file.ReadOptVector<T>(dataset_name);
        if (tmp.size() <= nimages) {
            v.resize(image0 + nimages);
            for (int i = 0; i < tmp.size(); i++)
                v[image0 + i] = tmp[i];
        }
    } catch (JFJochException &e) {
    }
}

std::string removeSuffix(const std::string &s, const std::string &suffix) {
    if (s.ends_with(suffix))
        return s.substr(0, s.size() - suffix.size());

    return s;
}

std::string dataset_name(const std::string &path) {
    std::string file = std::filesystem::path(path).filename().string();
    file = removeSuffix(file, "_master.h5");
    // If previous suffix was not found, try removing this one
    file = removeSuffix(file, ".h5");
    return file;
}

// Per-image reflections and lattices are written in the setting the images were INDEXED in; the
// unit cell, the run lattice and the space group beside them are in the setting the merge settled
// on, which the space-group search can re-seat to. /entry/MX/reindexMatrix is the integral change of
// basis between the two, so applying it here is what makes the file read as one consistent dataset.
// No matrix means the two settings are the same one.
CrystalLattice ApplyReindex(const CrystalLattice &latt, const std::optional<std::array<int32_t, 9>> &m) {
    if (!m)
        return latt;
    const auto &v = *m;
    return latt.Multiply(gemmi::Mat33(v[0], v[1], v[2], v[3], v[4], v[5], v[6], v[7], v[8]));
}

namespace {
// The reflections of a file are kept one of two ways (docs/HDF5.md). Files written since the table exists keep
// them as ONE table: each column a dataset over all the file's reflections, and image_reflection_offset /
// image_reflection_count, indexed by the image's number in the file, locating each image's rows. Older files
// keep one group of the same columns per image, /entry/reflections/image_NNNNNN - and so, as a view of the
// table, do the data files of a multi-file run, which their master links to. Which one a file has is read
// from the file itself.
bool HasReflectionTable(HDF5Object &file) {
    return file.Exists("/entry/reflections/image_reflection_count");
}

// The columns of a reflection group or table, as stored.
struct StoredReflections {
    std::vector<int32_t> h, k, l;
    std::vector<float> image_number, predicted_x, predicted_y, obs_x, obs_y, d, int_sum, int_err, bkg, var_bkg;
    std::vector<double> lp, qe, flight;
    std::vector<float> partiality, phi, zeta, image_scale_corr, dist_ewald;
    std::vector<uint8_t> observed, clipped, overloaded;
};

struct RowRange {
    hsize_t first;
    hsize_t count;
};

template <class T>
std::vector<T> ReadColumn(HDF5Object &group, const std::string &name, const std::optional<RowRange> &rows) {
    if (!rows)
        return group.ReadOptVector<T>(name);
    return group.ReadOptVector<T>(name, {rows->first}, {rows->count});
}

// The columns in group - rows of a table, or the whole of an image's group where rows is empty. For a still's
// store (StillReflection) the columns it does not keep are left unread.
StoredReflections ReadStoredReflections(HDF5Object &group, const std::optional<RowRange> &rows, bool stills) {
    StoredReflections s;
    s.h = ReadColumn<int32_t>(group, "h", rows);
    s.k = ReadColumn<int32_t>(group, "k", rows);
    s.l = ReadColumn<int32_t>(group, "l", rows);
    s.image_number = ReadColumn<float>(group, "observed_frame", rows);
    s.d = ReadColumn<float>(group, "d", rows);
    s.int_sum = ReadColumn<float>(group, "int_sum", rows);
    s.int_err = ReadColumn<float>(group, "int_err", rows);
    // Written since the merge stopped back-deriving it; older _process.h5 do not carry it.
    s.var_bkg = ReadColumn<float>(group, "background_variance", rows);
    s.lp = ReadColumn<double>(group, "lp", rows);
    // The sensor-efficiency part of lp, written since the correction existed. Absent in every
    // older file, and there the whole of lp is taken for Lorentz-polarization - which is what
    // those files mean, since nothing had corrected for the sensor when they were written.
    s.qe = ReadColumn<double>(group, "qe", rows);
    // The flight path, in the same reciprocal convention. Absent in every older file, and there
    // it is taken as 1: nothing had corrected for the flight path when those files were written.
    s.flight = ReadColumn<double>(group, "flight", rows);
    s.partiality = ReadColumn<float>(group, "partiality", rows);
    s.image_scale_corr = ReadColumn<float>(group, "image_scale_corr", rows);
    // Written since --mode scale started from the state the merge of --mode mx starts from; absent in
    // older files, where they read as zero and false.
    s.dist_ewald = ReadColumn<float>(group, "excitation_error", rows);
    s.overloaded = ReadColumn<uint8_t>(group, "overloaded", rows);
    if (!stills) {
        s.predicted_x = ReadColumn<float>(group, "predicted_x", rows);
        s.predicted_y = ReadColumn<float>(group, "predicted_y", rows);
        s.obs_x = ReadColumn<float>(group, "observed_x", rows);
        s.obs_y = ReadColumn<float>(group, "observed_y", rows);
        s.bkg = ReadColumn<float>(group, "background_mean", rows);
        s.phi = ReadColumn<float>(group, "delta_phi", rows);
        s.zeta = ReadColumn<float>(group, "zeta", rows);
        s.observed = ReadColumn<uint8_t>(group, "observed", rows);
        s.clipped = ReadColumn<uint8_t>(group, "clipped", rows);
    }

    const size_t n = s.h.size();
    if (n != s.l.size() || n != s.k.size() || n != s.d.size() || n != s.int_sum.size() || n != s.int_err.size()
        || n != s.image_number.size()
        || (!stills && (n != s.predicted_x.size() || n != s.predicted_y.size() || n != s.bkg.size())))
        throw JFJochException(JFJochExceptionCategory::HDF5, "Wrong size of reflections dataset");
    return s;
}

// A still's store (StillReflection) rather than full Reflections.
template <class ReflectionContainer>
constexpr bool IS_STILLS = std::is_same_v<typename ReflectionContainer::value_type, StillReflection>;

// Rows [begin, end) of s appended to reflections - as Reflections, or packed into a still's store.
template <class ReflectionContainer>
void AppendReflections(const StoredReflections &s, size_t begin, size_t end, ReflectionContainer &reflections,
                       const std::optional<std::array<int32_t, 9>> &reindex) {
    reflections.reserve(reflections.size() + (end - begin));
    for (size_t i = begin; i < end; i++) {
        int32_t hh = s.h[i], kk = s.k[i], ll = s.l[i];
        if (reindex) {
            const auto &m = *reindex;
            const int32_t h0 = hh, k0 = kk, l0 = ll;
            hh = m[0] * h0 + m[1] * k0 + m[2] * l0;
            kk = m[3] * h0 + m[4] * k0 + m[5] * l0;
            ll = m[6] * h0 + m[7] * k0 + m[8] * l0;
        }

        float lp_val = 0.0;
        if (s.lp.size() > i && s.lp[i] != 0.0)
            lp_val = static_cast<float>(1.0 / s.lp[i]);

        float qe_val = 1.0f;
        if (s.qe.size() > i && s.qe[i] != 0.0)
            qe_val = static_cast<float>(1.0 / s.qe[i]);

        float flight_val = 1.0f;
        if (s.flight.size() > i && s.flight[i] != 0.0)
            flight_val = static_cast<float>(1.0 / s.flight[i]);

        float partiality_val = -1.0f;
        if (s.partiality.size() > i && s.partiality[i] >= 0.0f)
            partiality_val = s.partiality[i];

        // A file written before this dataset existed has to have the non-signal variance reconstructed,
        // not zeroed. The combine takes var_bkg as the authoritative non-signal term, so a zero would
        // leave it the signal alone and weight a weak reflection by ~1/I instead of ~1/sigma^2 - orders
        // of magnitude too high, and worst exactly where the reflection is weakest. The integrator's own
        // identity sigma^2 = I + var_bkg inverts to recover what the file does not store.
        float var_bkg_val = std::max(0.0f, s.int_err[i] * s.int_err[i] - s.int_sum[i]);
        if (s.var_bkg.size() > i)
            var_bkg_val = s.var_bkg[i];

        // Default is 1.0, if we don't know any better
        const float image_scale_corr_val = s.image_scale_corr.size() > i ? s.image_scale_corr[i] : 1.0f;

        // Observed positions only as a pair.
        const bool obs = s.obs_x.size() > i && s.obs_y.size() > i;

        Reflection r{
            .h = static_cast<int16_t>(hh),
            .k = static_cast<int16_t>(kk),
            .l = static_cast<int16_t>(ll),
            .observed = s.observed.size() > i && s.observed[i],
            .clipped = s.clipped.size() > i && s.clipped[i],
            .overloaded = s.overloaded.size() > i && s.overloaded[i],
            .image_number = s.image_number[i],
            .delta_phi_deg = s.phi.size() > i ? s.phi[i] : NAN,
            .predicted_x = s.predicted_x.size() > i ? s.predicted_x[i] : NAN,
            .predicted_y = s.predicted_y.size() > i ? s.predicted_y[i] : NAN,
            .observed_x = obs ? s.obs_x[i] : NAN,
            .observed_y = obs ? s.obs_y[i] : NAN,
            .d = s.d[i],
            .I = s.int_sum[i],
            .bkg = s.bkg.size() > i ? s.bkg[i] : NAN,
            .var_bkg = var_bkg_val,
            .sigma = s.int_err[i],
            .dist_ewald = s.dist_ewald.size() > i ? s.dist_ewald[i] : 0.0f,
            .prescaling_corr = lp_val,
            .qe_corr = qe_val,
            .flight_corr = flight_val,
            .partiality = partiality_val,
            .zeta = s.zeta.size() > i ? s.zeta[i] : NAN,
            .image_scale_corr = image_scale_corr_val
        };
        if constexpr (IS_STILLS<ReflectionContainer>)
            reflections.push_back(Pack(r));
        else
            reflections.emplace_back(r);
    }
}

// One image's reflections, from its group.
template <class ReflectionContainer>
bool ReadReflectionsFromGroup(HDF5Object &file,
                              const std::string &image_group_name,
                              ReflectionContainer &reflections,
                              const std::optional<std::array<int32_t, 9>> &reindex) {
    if (!file.Exists("/entry/reflections") || !file.Exists(image_group_name))
        return false;

    // Every dataset is read through the image's own group, opened once: a full path from the file
    // would look the image up again among all the others in /entry/reflections for each of them.
    HDF5Group group(file, image_group_name);
    const auto s = ReadStoredReflections(group, std::nullopt, IS_STILLS<ReflectionContainer>);
    AppendReflections(s, 0, s.h.size(), reflections, reindex);
    return true;
}

// One image's reflections, from the table; false where the file has no table or no reflections of the image.
template <class ReflectionContainer>
bool ReadReflectionsFromTable(HDF5Object &file, size_t image, ReflectionContainer &reflections,
                              const std::optional<std::array<int32_t, 9>> &reindex) {
    if (!HasReflectionTable(file))
        return false;
    HDF5Group group(file, "/entry/reflections");
    if (group.GetDimension("image_reflection_count").at(0) <= image)
        return false;
    const auto count = group.ReadVector<uint32_t>("image_reflection_count", {image}, {1}).at(0);
    if (count == 0)
        return false;
    const auto offset = group.ReadVector<uint64_t>("image_reflection_offset", {image}, {1}).at(0);
    const auto s = ReadStoredReflections(group, RowRange{offset, count}, IS_STILLS<ReflectionContainer>);
    AppendReflections(s, 0, s.h.size(), reflections, reindex);
    return true;
}

// One image of a file with a reflection table: its number in the file, and the outcome its reflections go to.
struct TableImage {
    size_t image;
    IntegrationOutcome *outcome;
};

// The reflections of images from the file's table: the rows of images that are neighbours in the table are
// read together, about a million at a time.
void ReadReflectionTable(HDF5Object &file, const std::vector<TableImage> &images,
                         bool stills, const std::optional<std::array<int32_t, 9>> &reindex, ReflectionArena *arena) {
    HDF5Group group(file, "/entry/reflections");
    const auto offset = group.ReadVector<uint64_t>("image_reflection_offset");
    const auto count = group.ReadVector<uint32_t>("image_reflection_count");
    if (offset.size() != count.size())
        throw JFJochException(JFJochExceptionCategory::HDF5, "Wrong size of reflections index");

    // The images with reflections, in the order of their rows.
    std::vector<TableImage> order;
    for (const auto &i : images)
        if (i.image < count.size() && count[i.image] > 0)
            order.push_back(i);
    std::sort(order.begin(), order.end(),
              [&](const TableImage &a, const TableImage &b) { return offset[a.image] < offset[b.image]; });

    constexpr uint64_t SLAB_ROWS = 1 << 20;
    for (size_t j = 0; j < order.size();) {
        const uint64_t first = offset[order[j].image];
        uint64_t last = first;
        size_t j_end = j;
        while (j_end < order.size() && (j_end == j || last - first < SLAB_ROWS)) {
            last = std::max(last, offset[order[j_end].image] + count[order[j_end].image]);
            j_end++;
        }
        const auto s = ReadStoredReflections(group, RowRange{first, last - first}, stills);
        for (; j < j_end; j++) {
            const size_t img = order[j].image;
            auto &o = *order[j].outcome;
            const size_t begin = offset[img] - first;
            if (stills) {
                o.stills = StillVector(ArenaAllocator<StillReflection>(arena));
                o.stills.reserve(count[img]);
                AppendReflections(s, begin, begin + count[img], o.stills, reindex);
            }
            else
                AppendReflections(s, begin, begin + count[img], o.reflections, reindex);
        }
    }
}
} // namespace

template<class T>
std::optional<T> ReadElementMasterFirst(HDF5Object &master_file,
                                        HDF5Object &source_file,
                                        const std::string &path,
                                        hsize_t master_image,
                                        hsize_t source_image) {
    if (master_file.Exists(path))
        return master_file.ReadElement<T>(path, master_image);
    if (source_file.Exists(path))
        return source_file.ReadElement<T>(path, source_image);
    return {};
}

template<class T>
std::vector<T> ReadVectorMasterFirst(HDF5Object &master_file,
                                     HDF5Object &source_file,
                                     const std::string &path,
                                     const std::vector<hsize_t> &master_start,
                                     const std::vector<hsize_t> &source_start,
                                     const std::vector<hsize_t> &size) {
    if (master_file.Exists(path))
        return master_file.ReadOptVector<T>(path, master_start, size);
    if (source_file.Exists(path))
        return source_file.ReadOptVector<T>(path, source_start, size);
    return {};
}

void HDF5MetadataSource::ReadROIMetadata(HDF5ReadOnlyFile &file, JFJochReaderDataset &dataset) const {
    // ROI definitions live in /entry/roi_defs (kept separate from the per-image ROI
    // results in /entry/roi so that older readers, which iterate /entry/roi, are not
    // disturbed by the bitmap and definition subgroups).
    if (!file.Exists("/entry/roi_defs"))
        return;

    if (file.Exists("/entry/roi_defs/roi_map")) {
        auto dim = file.GetDimension("/entry/roi_defs/roi_map");   // [y, x]
        if (dim.size() == 2)
            dataset.roi_map = file.ReadOptVector<uint16_t>("/entry/roi_defs/roi_map",
                                                           {0, 0}, {dim[0], dim[1]});
    }

    ROIDefinition defs;
    for (const auto &name: file.FindLeafs("/entry/roi_defs")) {
        const std::string base = "/entry/roi_defs/" + name;
        // Skip the roi_map bitmask; only named ROI subgroups carry a definition.
        if (name == "roi_map" || !file.Exists(base + "/type"))
            continue;

        dataset.roi_bit_index[name] = static_cast<uint16_t>(file.GetInt(base + "/bit_index"));

        const std::string type = file.GetString(base + "/type");
        if (type == "box")
            defs.boxes.emplace_back(name, file.GetInt(base + "/min_x_pxl"), file.GetInt(base + "/max_x_pxl"),
                                          file.GetInt(base + "/min_y_pxl"), file.GetInt(base + "/max_y_pxl"));
        else if (type == "circle")
            defs.circles.emplace_back(name, file.GetFloat(base + "/center_x_pxl"), file.GetFloat(base + "/center_y_pxl"),
                                            file.GetFloat(base + "/radius_pxl"));
        else if (type == "azim") {
            const float qmin = file.GetFloat(base + "/q_min_recipA");
            const float qmax = file.GetFloat(base + "/q_max_recipA");
            float phi_min = 0, phi_max = 0;
            if (file.Exists(base + "/phi_min_deg") && file.Exists(base + "/phi_max_deg")) {
                phi_min = file.GetFloat(base + "/phi_min_deg");
                phi_max = file.GetFloat(base + "/phi_max_deg");
            }
            const float d_min = (qmax == 0.0f) ? 0.0f : 2.0f * static_cast<float>(PI) / qmax;
            const float d_max = (qmin == 0.0f) ? 0.0f : 2.0f * static_cast<float>(PI) / qmin;
            defs.azimuthal.emplace_back(name, d_min, d_max, phi_min, phi_max);
        }
    }

    if (!defs.boxes.empty() || !defs.circles.empty() || !defs.azimuthal.empty())
        dataset.experiment.ROI().SetROI(defs);
}

HDF5MetadataSource::OpenResult HDF5MetadataSource::Open(const std::string &filename,
                                                       const DiffractionExperiment &default_experiment) {
    try {
        // The reflection table of a _process.h5 is bitshuffle/LZ4 compressed and read through HDF5.
        RegisterHDF5Filter();
        auto dataset = std::make_shared<JFJochReaderDataset>();
        master_file = std::make_shared<HDF5ReadOnlyFile>(filename);
        master_filename = filename;
        dataset->experiment = default_experiment;

        // Image-layout state is accumulated locally while parsing, then handed to image_locator_
        // at the end. format stays NoFile if the master carries no image data.
        FileWriterFormat format = FileWriterFormat::NoFile;
        HDF5DataSetLayout data_layout = HDF5DataSetLayout::CONTIGUOUS;
        std::vector<HDF5ImageLocator::LegacyFile> legacy_format_files;
        std::vector<HDF5VirtualDatasetMapping> vds_data_mappings;
        size_t images_per_file = 1;

        std::filesystem::path master_path(filename);
        std::string master_file_directory = master_path.parent_path().string();

        dataset->arm_date = master_file->GetString("/entry/start_time");

        dataset->experiment.FilePrefix(dataset_name(filename));

        // JFJochReader is always using int32_t
        dataset->experiment.BitDepthImage(32);
        dataset->experiment.PixelSigned(true);

        size_t image_size_x = 0;
        size_t image_size_y = 0;
        // Of a multichannel master; only its first channel is read
        std::string first_channel;

        // The per-image analysis and metadata a master holds itself (VDS, integrated, or a _process.h5 that
        // holds no images at all).
        auto read_master_per_image = [&] {
        if (master_file->Exists("/entry/instrument/detector/detectorSpecific/data_collection_efficiency_image"))
            dataset->efficiency = master_file->ReadVector<float>(
                "/entry/instrument/detector/detectorSpecific/data_collection_efficiency_image");
        else
            dataset->efficiency = std::vector<float>(number_of_images, 1.0);

        dataset->xfel_pulse_id = master_file->ReadOptVector<uint64_t>("/entry/xfel/pulseID");
        dataset->xfel_event_code = master_file->ReadOptVector<uint64_t>("/entry/xfel/eventCode");
        dataset->storage_cell = master_file->ReadOptVector<uint64_t>(
                "/entry/instrument/detector/detectorSpecific/storage_cell_image");
        dataset->timestamp = master_file->ReadOptVector<uint64_t>("/entry/detector/timestamp");

        if (master_file->Exists("/entry/roi"))
            dataset->roi = master_file->FindLeafs("/entry/roi");

        for (const auto &s: dataset->roi) {
            dataset->roi_max.emplace_back(master_file->ReadVector<int64_t>("/entry/roi/" + s + "/max"));
            dataset->roi_sum.emplace_back(master_file->ReadVector<int64_t>("/entry/roi/" + s + "/sum"));
            dataset->roi_sum_sq.emplace_back(master_file->ReadVector<int64_t>("/entry/roi/" + s + "/sum_sq"));
            dataset->roi_npixel.emplace_back(master_file->ReadVector<int64_t>("/entry/roi/" + s + "/npixel"));
            dataset->roi_x.emplace_back(master_file->ReadVector<float>("/entry/roi/" + s + "/x"));
            dataset->roi_y.emplace_back(master_file->ReadVector<float>("/entry/roi/" + s + "/y"));
        }

        if (master_file->Exists("/entry/MX")) {
            if (master_file->Exists("/entry/MX/peakCountUnfiltered"))
                dataset->spot_count = master_file->ReadOptVector<float>("/entry/MX/peakCountUnfiltered");
            else
                dataset->spot_count = master_file->ReadOptVector<float>("/entry/MX/nPeaks");

            dataset->spot_count_low_res = master_file->ReadOptVector<float>("/entry/MX/peakCountLowRes");
            dataset->spot_count_indexed = master_file->ReadOptVector<float>("/entry/MX/peakCountIndexed");
            dataset->spot_count_ice_rings = master_file->ReadOptVector<float>("/entry/MX/peakCountIceRingRes");
            dataset->spot_count_ice_control = master_file->ReadOptVector<float>("/entry/MX/peakCountIceRingControl");

            dataset->indexing_result = master_file->ReadOptVector<float>("/entry/MX/imageIndexed");
            dataset->merge_result = master_file->ReadOptVector<float>("/entry/MX/imageMerged");
            dataset->bkg_estimate = master_file->ReadOptVector<float>("/entry/MX/bkgEstimate");
            dataset->spindle_blind_fraction = master_file->ReadOptVector<float>("/entry/MX/spindleBlindFraction");
            dataset->ice_ring_score = master_file->ReadOptVector<float>("/entry/MX/iceRingScore");
            dataset->resolution_estimate = master_file->ReadOptVector<float>("/entry/MX/resolutionEstimate");
            dataset->profile_radius = master_file->ReadOptVector<float>("/entry/MX/profileRadius");
            // Master files write indexedLatticeCount; data files / the per-file MX
            // plugin use indexingLatticeCount. Accept either for backward compatibility.
            dataset->indexing_lattice_count = master_file->ReadOptVector<float>("/entry/MX/indexedLatticeCount");
            if (dataset->indexing_lattice_count.empty())
                dataset->indexing_lattice_count = master_file->ReadOptVector<float>("/entry/MX/indexingLatticeCount");
            dataset->mosaicity_deg = master_file->ReadOptVector<float>("/entry/MX/mosaicity");
            dataset->b_factor = master_file->ReadOptVector<float>("/entry/MX/bFactor");
            dataset->image_scale_factor = master_file->ReadOptVector<float>("/entry/MX/imageScaleFactor");
            dataset->image_scale_cc = master_file->ReadOptVector<float>("/entry/MX/imageScaleCC");
            dataset->integrated_reflections = master_file->ReadOptVector<float>("/entry/MX/integratedReflections");
            dataset->sweep_quality = master_file->ReadOptVector<uint8_t>("/entry/MX/sweepQuality");
            if (master_file->Exists("/entry/MX/sweepQualityReasons")) {
                const auto dim = master_file->GetDimension("/entry/MX/sweepQualityReasons");
                for (size_t i = 0; i < (dim.empty() ? 0 : dim[0]); i++)
                    dataset->sweep_quality_reasons.push_back(
                        master_file->ReadElement<std::string>("/entry/MX/sweepQualityReasons", i)
                                .value_or(""));
            }
            dataset->frame_disposition = master_file->ReadOptVector<uint8_t>("/entry/MX/frameDisposition");
            if (master_file->Exists("/entry/MX/frameDispositionCodes")) {
                const auto dim = master_file->GetDimension("/entry/MX/frameDispositionCodes");
                for (size_t i = 0; i < (dim.empty() ? 0 : dim[0]); i++)
                    dataset->frame_disposition_codes.push_back(
                        master_file->ReadElement<std::string>("/entry/MX/frameDispositionCodes", i)
                                .value_or(""));
            }
        }
        if (master_file->Exists("/entry/image")) {
            dataset->max_value = master_file->ReadOptVector<int64_t>("/entry/image/max_value");
            dataset->pixel_sum = master_file->ReadOptVector<int64_t>("/entry/image/pixel_sum");
        }
        };

        leading_missing_images_ = 0;
        if (master_file->Exists("/entry/data/data")) {
            HDF5DataSet data_dataset(*master_file, "/entry/data/data");
            HDF5Dcpl dcpl(data_dataset);
            data_layout = dcpl.GetLayout();

            auto dim = GetDimension(*master_file, "/entry/data/data");
            number_of_images = dim[0];
            image_size_y = dim[dim.size() - 2];
            image_size_x = dim[dim.size() - 1];
            if (dim.size() == 4)
                first_channel = master_file->ReadElement<std::string>("/entry/data/channel", 0).value_or("");

            images_per_file = number_of_images;
            if (data_layout == HDF5DataSetLayout::VIRTUAL)
                vds_data_mappings = ReadVDSImageMappings(*master_file, "/entry/data/data");

            read_master_per_image();

            format = FileWriterFormat::NXmxVDS;
        } else if (master_file->IsExternalLink("/entry/data/data_000001") || master_file->Exists("/entry/data/data_000001")) {
            // The data files by their LINKS: Exists() also asks for the linked file to open, and a master
            // whose first data file was broken read back as one with no images and no word why.
            format = FileWriterFormat::NXmxLegacy;
            data_layout = HDF5DataSetLayout::CONTIGUOUS;

            legacy_format_files.clear();

            images_per_file = 0;
            number_of_images = 0;
            uint32_t nfiles = 0;

            std::filesystem::path file_path(filename);
            std::filesystem::path directory = file_path.parent_path();

            // The images a data file holds, from the first one that opens: a data file missing from an
            // archive or broken in it is then a gap of that many images, and the files after it keep
            // their place in the sweep. That file is too short where its last images were lost and it was written
            // by Jungfraujoch up to 1.0.2; image_nr_low of the next one that opens then tells.
            for (uint32_t i = 1, opened = 0; opened < 2; i++) {
                const std::string dname = fmt::format("/entry/data/data_{:06d}", i);
                if (!master_file->IsExternalLink(dname) && !master_file->Exists(dname))
                    break;
                try {
                    const auto [linked_file, data_path] = master_file->GetLinkedTarget(dname);
                    HDF5ReadOnlyFile data_file(ResolveRelativeToMaster(directory.string(), linked_file));
                    if (opened++ == 0)
                        images_per_file = GetDimension(data_file, data_path)[0];
                    else if (HDF5DataSet images(data_file, data_path); images.AttrExists("image_nr_low"))
                        images_per_file = std::max<size_t>(images_per_file,
                                                           (images.ReadAttrInt("image_nr_low") - 1) / (i - 1));
                } catch (JFJochException &) {
                }
            }
            if (images_per_file == 0)
                throw JFJochException(JFJochExceptionCategory::HDF5,
                                      "Master file links to data files, but none of them could be read");
            leading_missing_images_ = 0;
            uint32_t leading_missing_files = 0;

            while (true) {
                std::string dname = fmt::format("/entry/data/data_{:06d}", nfiles + 1);
                if (!master_file->IsExternalLink(dname) && !master_file->Exists(dname))
                    break;

                size_t fimages = 0;
                // Where the file's frames sit in the sweep, which starts at the first file that reads -
                // as a sweep of one file per frame starts at the first frame that is there.
                const size_t frame0 = static_cast<size_t>(nfiles) * images_per_file;
                const size_t offset = static_cast<size_t>(nfiles - leading_missing_files) * images_per_file;

                try {
                    // The link names both the file and the dataset inside it. DECTRIS and this
                    // system always call that dataset /entry/data/data, but a Diamond-written
                    // master links to a plain /data - so looking up a fixed name found nothing,
                    // and a full sweep read back as zero images.
                    const auto [linked_file, data_path] = master_file->GetLinkedTarget(dname);
                    const auto fname = ResolveRelativeToMaster(directory.string(), linked_file);

                    HDF5ReadOnlyFile data_file(fname);

                    // The image size comes from the array itself, as it does for a VDS master.
                    // detectorSpecific/x_pixels_in_detector is a DECTRIS extension rather than
                    // NXmx, so a third-party writer has no reason to emit it.
                    const auto dim = GetDimension(data_file, data_path);
                    // A DECTRIS data file states the frames it holds; where that is not its place in the
                    // sweep, its frames are left out rather than given another frame's angle.
                    if (HDF5DataSet images(data_file, data_path); images.AttrExists("image_nr_low")
                        && images.ReadAttrInt("image_nr_low") != static_cast<int64_t>(frame0) + 1)
                        throw JFJochException(JFJochExceptionCategory::HDF5,
                                              fmt::format("its frames start at {}, not at {}",
                                                          images.ReadAttrInt("image_nr_low"), frame0 + 1));
                    fimages = dim[0];
                    if (image_size_x == 0) {
                        image_size_y = dim[dim.size() - 2];
                        image_size_x = dim[dim.size() - 1];
                    }

                    legacy_format_files.push_back({fname, data_path});

                    if (nfiles == 0 && data_file.Exists("/entry/roi"))
                        dataset->roi = data_file.FindLeafs("/entry/roi");

                    dataset->roi_max.resize(dataset->roi.size());
                    dataset->roi_npixel.resize(dataset->roi.size());
                    dataset->roi_sum.resize(dataset->roi.size());
                    dataset->roi_sum_sq.resize(dataset->roi.size());
                    dataset->roi_x.resize(dataset->roi.size());
                    dataset->roi_y.resize(dataset->roi.size());

                    for (int i = 0; i < dataset->roi.size(); i++) {
                        auto roi_name = dataset->roi[i];
                        ReadVector(dataset->roi_max.at(i),
                                   data_file, "/entry/roi/" + roi_name + "/max",
                                   offset, fimages);
                        ReadVector(dataset->roi_npixel.at(i),
                                   data_file, "/entry/roi/" + roi_name + "/npixel",
                                   offset, fimages);

                        ReadVector(dataset->roi_sum.at(i),
                                   data_file, "/entry/roi/" + roi_name + "/sum",
                                   offset, fimages);

                        ReadVector(dataset->roi_sum_sq.at(i),
                                   data_file, "/entry/roi/" + roi_name + "/sum_sq",
                                   offset, fimages);

                        ReadVector(dataset->roi_x.at(i),
                                   data_file, "/entry/roi/" + roi_name + "/x",
                                   offset, fimages);

                        ReadVector(dataset->roi_y.at(i),
                                   data_file, "/entry/roi/" + roi_name + "/y",
                                   offset, fimages);
                    }

                    if (data_file.Exists("/entry/detector")) {
                        ReadVector(dataset->efficiency,
                                   data_file, "/entry/detector/data_collection_efficiency_image",
                                   offset, fimages);
                    }

                    ReadVector(dataset->xfel_pulse_id, data_file, "/entry/xfel/pulseID",
                               offset, fimages);
                    ReadVector(dataset->xfel_event_code, data_file, "/entry/xfel/eventCode",
                               offset, fimages);
                    ReadVector(dataset->storage_cell, data_file, "/entry/detector/storage_cell_image",
                               offset, fimages);
                    ReadVector(dataset->timestamp, data_file, "/entry/detector/timestamp",
                               offset, fimages);

                    if (data_file.Exists("/entry/MX")) {
                        if (data_file.Exists("/entry/MX/peakCountUnfiltered"))
                            ReadVector(dataset->spot_count,
                                       data_file, "/entry/MX/peakCountUnfiltered",
                                       offset, fimages);
                        else
                            ReadVector(dataset->spot_count,
                                       data_file, "/entry/MX/nPeaks",
                                       offset, fimages);

                        ReadVector(dataset->spot_count_ice_control,
                                   data_file, "/entry/MX/peakCountIceRingControl",
                                   offset, fimages);
                        ReadVector(dataset->spot_count_ice_rings,
                                   data_file, "/entry/MX/peakCountIceRingRes",
                                   offset, fimages);

                        ReadVector(dataset->spot_count_low_res,
                                   data_file, "/entry/MX/peakCountLowRes",
                                   offset, fimages);

                        ReadVector(dataset->spot_count_indexed,
                                   data_file, "/entry/MX/peakCountIndexed",
                                   offset, fimages);

                        ReadVector(dataset->indexing_result,
                                   data_file, "/entry/MX/imageIndexed",
                                   offset, fimages);

                        ReadVector(dataset->bkg_estimate,
                                   data_file, "/entry/MX/bkgEstimate",
                                   offset, fimages);

                        ReadVector(dataset->spindle_blind_fraction,
                                   data_file, "/entry/MX/spindleBlindFraction",
                                   offset, fimages);

                        ReadVector(dataset->ice_ring_score,
                                   data_file, "/entry/MX/iceRingScore",
                                   offset, fimages);

                        ReadVector(dataset->profile_radius,
                                   data_file, "/entry/MX/profileRadius",
                                   offset, fimages);

                        ReadVector(dataset->indexing_lattice_count,
                                   data_file, "/entry/MX/indexingLatticeCount",
                                   offset, fimages);

                        ReadVector(dataset->mosaicity_deg,
                                   data_file, "/entry/MX/mosaicity",
                                   offset, fimages);

                        ReadVector(dataset->b_factor,
                                   data_file, "/entry/MX/bFactor",
                                   offset, fimages);

                        ReadVector(dataset->resolution_estimate,
                                   data_file, "/entry/MX/resolutionEstimate",
                                   offset, fimages);
                    }

                    if (data_file.Exists("/entry/image")) {
                        ReadVector(dataset->max_value,
                                   data_file, "/entry/image/max_value",
                                   offset, fimages);
                        ReadVector(dataset->pixel_sum,
                                   data_file, "/entry/image/pixel_sum",
                                   offset, fimages);
                    }
                } catch (JFJochException &e) {
                    if (fimages == 0 && number_of_images == 0) {
                        leading_missing_files++;
                        leading_missing_images_ += images_per_file;
                        Logger("HDF5Reader").Warning("{} cannot be read ({}): the sweep starts after its {} images",
                                                     dname, e.what(), images_per_file);
                    } else if (fimages == 0) {
                        legacy_format_files.push_back({"", ""});
                        Logger("HDF5Reader").Warning("{} cannot be read ({}): its {} images are left out as a gap "
                                                     "in the sweep", dname, e.what(), images_per_file);
                    } else {
                        // Everything else read here is optional per-image metadata; say why it is missing.
                        Logger("HDF5Reader").Warning("{}: {}", dname, e.what());
                    }
                }

                if (fimages > 0)
                    number_of_images = offset + fimages;
                nfiles++;
            }

            // The master says where its images are. If none of them could be read, that is a
            // broken dataset, not an empty one - processing it would end in a "no images"
            // warning and a successful exit over a sweep that is sitting right there.
            if (number_of_images == 0)
                throw JFJochException(JFJochExceptionCategory::HDF5,
                                      "Master file links to data files, but no images could be read from them");
        } else {
            image_size_x = master_file->GetInt("/entry/instrument/detector/detectorSpecific/x_pixels_in_detector");
            image_size_y = master_file->GetInt("/entry/instrument/detector/detectorSpecific/y_pixels_in_detector");
            number_of_images = 0;
            // A _process.h5 of an input it could not link to holds the per-image analysis without the
            // images: as many images as it has per-image entries, none of them with pixels.
            if (master_file->Exists("/entry/detector/number")) {
                number_of_images = master_file->GetDimension("/entry/detector/number")[0];
                images_per_file = number_of_images;
                read_master_per_image();
            }
        }

        if (master_file->Exists("/entry/MX")) {
            auto indexing = master_file->GetString("/entry/MX/indexing_algorithm", "none");
            if (indexing == "fft" || indexing == "FFT (CUDA)" || indexing == "FFT (FFTW)")
                dataset->experiment.IndexingAlgorithm(IndexingAlgorithmEnum::FFT);
            else if (indexing == "ffbidx" || indexing == "FFBIDX")
                dataset->experiment.IndexingAlgorithm(IndexingAlgorithmEnum::FFBIDX);
        }

        auto ring_current_A = master_file->GetOptFloat("/entry/source/current");
        if (ring_current_A) dataset->experiment.RingCurrent_mA(ring_current_A.value() * 1000.0);

        dataset->file_detect_ice_rings =
            master_file->GetOptBool("/entry/instrument/detector/detectorSpecific/detect_ice_rings");
        dataset->experiment.DetectIceRings(dataset->file_detect_ice_rings.value_or(false));
        dataset->experiment.PoniRot1_rad(
            master_file->GetOptFloat("/entry/instrument/detector/transformations/rot1").value_or(0.0));
        dataset->experiment.PoniRot2_rad(
            master_file->GetOptFloat("/entry/instrument/detector/transformations/rot2").value_or(0.0));
        dataset->experiment.PoniRot3_rad(
            master_file->GetOptFloat("/entry/instrument/detector/transformations/rot3").value_or(0.0));
        // A detector swung out on a 2theta arm - routine in chemical crystallography - and any other
        // rotation the file puts in the detector's chain. It turns the detector about the sample, so
        // it carries the whole square-on geometry with it and composes on the left of the PONI
        // rotation the file states directly.
        if (const auto chain = ReadDetectorRotationChain(master_file.get())) {
            float rot1 = 0, rot2 = 0, rot3 = 0;
            PoniAnglesFromMatrix(chain.value()
                                     * PoniRotMatrix(dataset->experiment.GetPoniRot1_rad(),
                                                     dataset->experiment.GetPoniRot2_rad(),
                                                     dataset->experiment.GetPoniRot3_rad()),
                                 rot1, rot2, rot3);
            dataset->experiment.PoniRot1_rad(rot1).PoniRot2_rad(rot2).PoniRot3_rad(rot3);
            Logger("HDF5Reader").Info("Detector placed by its NXmx transformation chain: "
                                      "rot1 {:.5f} rot2 {:.5f} rot3 {:.5f} rad", rot1, rot2, rot3);
        }
        dataset->experiment.SampleTemperature_K(ReadSampleTemperature_K(*master_file));

        // NXmx makes beam_center_x/y, distance and x_pixel_size optional: the detector module's geometry is
        // what places the detector. A file that states none of them (DIALS dxtbx.any2nexus writes none) is
        // read from that geometry instead.
        std::optional<NXmxModuleGeometry> module_geometry;
        auto from_module = [&]() -> const NXmxModuleGeometry & {
            if (!module_geometry) {
                module_geometry = ReadNXmxModuleGeometry(*master_file);
                Logger("HDF5Reader").Info("Geometry from the NXmx detector module: beam {:.2f} {:.2f} px, "
                                          "distance {:.2f} mm, pixel {:.4f} mm",
                                          module_geometry->beam_x_pxl, module_geometry->beam_y_pxl,
                                          module_geometry->distance_m * 1e3f, module_geometry->pixel_size_m * 1e3f);
            }
            return *module_geometry;
        };

        if (master_file->Exists("/entry/instrument/detector/beam_center_x")) {
            dataset->experiment.BeamX_pxl(master_file->GetFloat("/entry/instrument/detector/beam_center_x"));
            dataset->experiment.BeamY_pxl(master_file->GetFloat("/entry/instrument/detector/beam_center_y"));
        } else
            dataset->experiment.BeamX_pxl(from_module().beam_x_pxl).BeamY_pxl(from_module().beam_y_pxl);

        const auto file_distance = ReadLengthWithFallback_m(*master_file,
                                                            {"/entry/instrument/detector/distance",
                                                             "/entry/instrument/detector/detector_distance",
                                                             "/entry/instrument/detector_distance"});
        float det_distance = file_distance ? file_distance.value() : from_module().distance_m;
        if (det_distance < 0.001)
            det_distance = 0.1; // Set to 100 mm, if det distance is less than 1 mm
        dataset->experiment.DetectorDistance_mm(det_distance * 1000.0);

        const float incident_wavelength_A = master_file->GetFloat("/entry/instrument/beam/incident_wavelength");

        // NXmx incident_wavelength_spread is the absolute FWHM (Angstrom); store it
        // as the relative bandwidth FWHM (dlambda/lambda) used internally.
        if (const auto spread = master_file->GetOptFloat("/entry/instrument/beam/incident_wavelength_spread"))
            if (incident_wavelength_A > 0.0f)
                dataset->experiment.BandwidthFWHM(spread.value() / incident_wavelength_A);

        dataset->error_value = master_file->GetOptInt("/entry/instrument/detector/error_value");
        // The energy of one count of a JUNGFRAU's converted images (written in eV)
        if (const auto factor_eV = master_file->GetOptFloat("/entry/instrument/detector/jungfrau_conversion_factor"))
            dataset->experiment.JungfrauConversionFactor_keV(factor_eV.value() / 1000.0f);

        dataset->jfjoch_release = master_file->GetString("/entry/instrument/detector/detectorSpecific/jfjoch_release");

        InstrumentMetadata metadata;
        metadata.InstrumentName(master_file->GetString("/entry/instrument/name"));
        metadata.SourceName(master_file->GetString("/entry/source/name"));
        metadata.SourceType(master_file->GetString("/entry/source/type"));
        // NeXus states the beam as the source's probe; a file without one is told by its wavelength
        std::optional<bool> electrons;
        if (const std::string probe = master_file->GetString("/entry/source/probe"); !probe.empty())
            electrons = (probe == "electron");
        dataset->experiment.ImportInstrumentMetadata(metadata).IncidentWavelength_A(incident_wavelength_A, electrons);

        // The rotation axis is whatever the file calls it. The name is free-form throughout the API,
        // the CBOR stream and the writer, so looking only for "omega" - as this did - read a sweep
        // recorded as "phi" back as stills, silently. Prefer an axis that actually turns; fall back
        // to a stationary one, which still says where the head was.
        const std::string gonio_group = GoniometerGroup(*master_file);
        if (!gonio_group.empty()) {
            // A Smargon chi/phi is tagged with equipment_component - it is a head position, not the
            // spindle. Recognised by that tag and not by name: phi is an ordinary spindle name in MX,
            // so a file from anywhere else must not have its rotation axis read back as a head
            // position, nor its spindle mistaken for one here.
            auto is_smargon_axis = [this, &gonio_group](const std::string &name) {
                const std::string dname = gonio_group + "/" + name;
                if (!master_file->Exists(dname))
                    return false;
                HDF5DataSet axis(*master_file, dname);
                return axis.AttrExists("equipment_component")
                       && (axis.ReadAttrStr("equipment_component") == "smargon");
            };

            // A file may report more than one axis as turning without saying which is the scan: every
            // axis is a per-frame array, and beamline software has been seen to fill the ones that did
            // not move with ramps of their own (1584, 30 and 0.2 deg a frame beside a 0.1 deg scan), or
            // to record a parked axis's read-back jitter or drift. No rule on the header tells these
            // apart, so the frames do: the first credible axis in file order is the run's start, the
            // others are kept as hypotheses for the rotation first pass (other_turning_axes). An axis
            // turning half a turn or more during one image is never a scan: the frames cannot sample
            // it, the same reflections pass on every frame. Where more than one axis turns, neither is
            // one that states no rotation during an image (its _end the same as its angle). Wide
            // spacing between screening images is still accepted: the rotation within an image counts.
            std::vector<GoniometerAxis> turning;
            std::optional<GoniometerAxis> stationary;
            for (const auto &name: master_file->FindLeafs(gonio_group)) {
                if (is_smargon_axis(name))
                    continue;
                auto axis = ReadAxis(master_file.get(), name, gonio_group);
                if (!axis.has_value())
                    continue;
                if (axis->IsScanning())
                    turning.push_back(*axis);
                else if (!stationary.has_value())
                    stationary = axis;
            }
            std::optional<GoniometerAxis> scan;
            for (const auto &axis: turning) {
                const float wedge = std::fabs(axis.GetWedge_deg());
                if (wedge >= 180.0f || (turning.size() > 1 && wedge == 0.0f))
                    continue;
                if (scan.has_value())
                    dataset->other_turning_axes.push_back(axis);
                else
                    scan = axis;
            }
            if (turning.size() > 1 || (turning.size() == 1 && !scan.has_value())) {
                std::string list;
                for (const auto &axis: turning)
                    list += fmt::format("{}{} {:.4g} deg", list.empty() ? "" : ", ", axis.GetName(),
                                        axis.GetWedge_deg());
                Logger("HDF5Reader").Warning("The file reports {} goniometer axis(es) turning per image ({}); {}",
                                             turning.size(), list,
                                             scan.has_value()
                                             ? "the run starts about " + scan->GetName()
                                               + (dataset->other_turning_axes.empty()
                                                  ? std::string(", the only one that can be a scan")
                                                  : ", and the first pass decides between the axes that can be a scan")
                                             : "none of them can be a scan (half a turn or more, or no turn, "
                                               "per image)");
            }
            if (scan.has_value())
                dataset->experiment.Goniometer(scan);
            else if (stationary.has_value())
                dataset->experiment.Goniometer(stationary);

            // chi and phi are ordinary stationary axes in the file; the settings still keep them in
            // their own Smargon field, so put them back there. Without this a re-opened file lost
            // the head position entirely - nothing in reader/ read it.
            std::optional<GoniometerAxis> chi, phi;
            if (is_smargon_axis("chi"))
                chi = ReadAxis(master_file.get(), "chi", gonio_group);
            if (is_smargon_axis("phi"))
                phi = ReadAxis(master_file.get(), "phi", gonio_group);
            if (chi.has_value() || phi.has_value()) {
                SmargonPosition smargon;
                if (chi.has_value()) {
                    smargon.chi_deg = chi->GetStart_deg();
                    smargon.chi_axis = chi->GetAxis();
                }
                if (phi.has_value()) {
                    smargon.phi_deg = phi->GetStart_deg();
                    smargon.phi_axis = phi->GetAxis();
                }
                dataset->experiment.Smargon(smargon);
            }
            if (const auto gonio = dataset->experiment.GetGoniometer(); gonio && gonio->IsScanning())
                ReadScans(*dataset, gonio_group, *gonio);
        }

        if (!dataset->experiment.GetGoniometer().has_value()) {
            bool axis_stated = true;
            if (auto tilt = ReadStageTilt(*master_file, leading_missing_images_ + number_of_images,
                                          leading_missing_images_, axis_stated)) {
                dataset->experiment.Goniometer(tilt);
                dataset->rotation_axis_unstated = !axis_stated;
            }
        }

        // Independent of the axis: a grid scan can be taken at a given head position, so the two are
        // not alternatives.
        if (master_file->Exists("/entry/sample/grid_scan")) {
            GridScanSettings grid(
                master_file->GetInt("/entry/sample/grid_scan/n_fast"),
                master_file->GetFloat("/entry/sample/grid_scan/step_x") * 1e6f,
                master_file->GetFloat("/entry/sample/grid_scan/step_y") * 1e6f,
                master_file->GetOptBool("/entry/sample/grid_scan/snake_scan").value_or(false),
                master_file->GetOptBool("/entry/sample/grid_scan/vertical_scan").value_or(false)
            );
            grid.ImageNum(number_of_images);
            dataset->experiment.GridScan(grid);
        }

        auto tmp = master_file->ReadOptVector<float>("/entry/sample/unit_cell");
        if (tmp.size() == 6)
            dataset->experiment.SetUnitCell(UnitCell{
                .a = tmp[0],
                .b = tmp[1],
                .c = tmp[2],
                .alpha = tmp[3],
                .beta = tmp[4],
                .gamma = tmp[5]
            });
        if (const auto e = master_file->ReadOptVector<float>("/entry/sample/unit_cell_esd"); e.size() == 6)
            dataset->unit_cell_esd = UnitCell{.a = e[0], .b = e[1], .c = e[2], .alpha = e[3], .beta = e[4], .gamma = e[5]};
        // The name carries the setting, the number cannot ("R 3:R" reads back as "R 3:H"), so the
        // name is preferred; the number is the fallback for a file written before it was recorded.
        if (const auto *sg = gemmi::find_spacegroup_by_name(master_file->GetString("/entry/sample/space_group")))
            dataset->experiment.SetSpaceGroup(*sg);
        else
            dataset->experiment.SpaceGroupNumber(master_file->GetOptInt("/entry/sample/space_group_number"));
        // The setting the cell and space group just read are in, relative to the setting the per-image
        // reflections and lattices were written in. Absent on every file written before the offline
        // analysis started recording it, and on every run that never re-seated its lattice - both mean
        // the identity, and both are read as such.
        if (const auto m = master_file->ReadOptVector<int32_t>("/entry/MX/reindexMatrix"); m.size() == 9)
            dataset->reindex_matrix = std::array<int32_t, 9>{m[0], m[1], m[2], m[3], m[4],
                                                             m[5], m[6], m[7], m[8]};
        if (const auto f = master_file->ReadOptVector<double>("/entry/MX/stillsRockingWidthFormula"); f.size() == 3) {
            StillsRunWidth w{.gamma0 = f[0], .gamma_e = f[1], .bandwidth_sigma = f[2]};
            if (const auto r = master_file->ReadOptVector<double>("/entry/MX/stillsRadialScale"); r.size() == 1)
                w.radial_scale = r[0];
            w.table_dstar = master_file->ReadOptVector<double>("/entry/MX/stillsRockingWidthTableDstar");
            w.table_s = master_file->ReadOptVector<double>("/entry/MX/stillsRockingWidthTable");
            if (w.table_dstar.size() != w.table_s.size()) {
                w.table_dstar.clear();
                w.table_s.clear();
            }
            dataset->stills_run_width = w;
        }
        if (const auto c = master_file->ReadOptVector<float>("/entry/MX/stillsGivenUnitCell"); c.size() == 6)
            dataset->stills_given_cell = UnitCell{.a = c[0], .b = c[1], .c = c[2], .alpha = c[3], .beta = c[4], .gamma = c[5]};
        // The rotation run's lattice as its end message left it, in the setting of the cell and group above
        if (const auto l = master_file->ReadOptVector<float>("/entry/MX/rotationLatticeIndexed"); l.size() == 9)
            dataset->rotation_lattice = CrystalLattice(l);
        // ... and the lattice its images were integrated on, with its Bravais class, in the setting they are written in
        if (const auto l = master_file->ReadOptVector<float>("/entry/MX/integrationLattice"); l.size() == 9) {
            const std::string centring = master_file->GetString("/entry/MX/integrationLatticeCentring");
            const std::string system = master_file->GetString("/entry/MX/integrationLatticeSystem");
            for (int s = 0; s <= static_cast<int>(gemmi::CrystalSystem::Cubic); ++s)
                if (system == gemmi::crystal_system_str(static_cast<gemmi::CrystalSystem>(s)) && centring.size() == 1) {
                    dataset->integration_lattice = CrystalLattice(l);
                    dataset->integration_lattice_type = LatticeMessage{.centering = centring[0], .niggli_class = 0,
                                                                       .crystal_system = static_cast<gemmi::CrystalSystem>(s)};
                }
        }
        dataset->experiment.SampleName(master_file->GetString("/entry/sample/name"));


        if (master_file->Exists("/entry/instrument/attenuator"))
            dataset->experiment.AttenuatorTransmission(
                master_file->GetOptFloat("/entry/instrument/attenuator/attenuator_transmission"));
        auto total_flux = master_file->GetOptFloat("/entry/instrument/beam/total_flux");
        if (total_flux.has_value() && total_flux.value() < 0)
            total_flux.reset();   // negative value is an "unknown flux" sentinel; treat as absent
        dataset->experiment.TotalFlux(total_flux);

        // NXmx incident_beam_size is one two-element array in the order x, y; the settings hold
        // it as two lengths in micrometres.
        if (master_file->Exists("/entry/instrument/beam/incident_beam_size")) {
            HDF5DataSet beam_size(*master_file, "/entry/instrument/beam/incident_beam_size");
            std::vector<float> size;
            beam_size.ReadVector(size);
            if (size.size() == 2) {
                const float to_um = LengthUnitFactor(beam_size, "incident_beam_size") * 1e6f;
                dataset->experiment.BeamSizeX_um(size[0] * to_um);
                dataset->experiment.BeamSizeY_um(size[1] * to_um);
            }
        }

        if (master_file->Exists("/entry/azint") && master_file->Exists("/entry/azint/bin_to_q")) {
            HDF5DataSet bin_to_q_dataset(*master_file, "/entry/azint/bin_to_q");
            HDF5DataSpace bin_to_q_dataspace(bin_to_q_dataset);
            auto dim = bin_to_q_dataspace.GetDimensions();

            if (dim.size() == 1) {
                dataset->azimuthal_bins = 0;
                dataset->q_bins = dim[0];
                bin_to_q_dataset.ReadVector(dataset->az_int_bin_to_q);
            } else if (dim.size() == 2) {
                dataset->azimuthal_bins = dim[0];
                dataset->q_bins = dim[1];
                dataset->az_int_bin_to_q.resize(dim[0] * dim[1]);
                bin_to_q_dataset.ReadVector(dataset->az_int_bin_to_q, {0, 0}, dim);
            } else
                throw JFJochException(JFJochExceptionCategory::HDF5, "Wrong dimension of /entry/azint/image dataset");
            if (master_file->Exists("/entry/azint/bin_to_phi")) {
                HDF5DataSet bin_to_phi_dataset(*master_file, "/entry/azint/bin_to_phi");
                if (dataset->q_bins > 0) {
                    dataset->az_int_bin_to_phi.resize(dim[0] * dim[1]);
                    bin_to_phi_dataset.ReadVector(dataset->az_int_bin_to_phi, {0, 0}, dim);
                } else {
                    bin_to_phi_dataset.ReadVector(dataset->az_int_bin_to_phi);
                }
            }
        }

        // Read fluorescence spectrum if present
        if (master_file->Exists("/entry/instrument/fluorescence")) {
            auto energy = master_file->ReadOptVector<float>("/entry/instrument/fluorescence/energy");
            auto data = master_file->ReadOptVector<float>("/entry/instrument/fluorescence/data");
            if (!energy.empty() && energy.size() == data.size())
                dataset->experiment.FluorescenceSpectrum(XrayFluorescenceSpectrum(energy, data));
        }

        auto detector_name = master_file->GetString("/entry/instrument/detector/description");

        DetectorSetup detector = DetDECTRIS(image_size_x, image_size_y, detector_name, {});
        if (master_file->Exists("/entry/instrument/detector/x_pixel_size"))
            detector.PixelSize_um(ReadLength_m(*master_file, "/entry/instrument/detector/x_pixel_size") * 1e6);
        else
            detector.PixelSize_um(from_module().pixel_size_m * 1e6);
        // Whether the stored image is mirrored in Y. A file written before this was recorded is
        // mirrored - that is the only thing Jungfraujoch has ever produced - so absence means true.
        detector.MirrorY(master_file
                         ->GetOptBool("/entry/instrument/detector/detectorSpecific/mirror_y")
                         .value_or(true));
        // How the stored image sits in the detector plane. A different setting from mirror_y above,
        // recorded separately by the writer; absence means the identity, which is what a file written
        // before it existed - or by anything else - describes.
        // NXmx states this in the pixel directions of the whole-image module, which is where it is read
        // from first; detectorSpecific carries the same setting for a file this system wrote, and is the
        // fallback for one whose module group says nothing usable - or that has no whole-image module,
        // being written as its modules one by one. Only a file with neither falls back to the first of
        // those modules, whose axes are its own placement as well as the image's. Absence of all three
        // means the identity.
        const auto quarter_turns = master_file->GetOptInt(
                "/entry/instrument/detector/detectorSpecific/detector_orientation_quarter_turns");
        std::optional<DetectorOrientation> orientation = ReadModuleOrientation(
                master_file.get(), "/entry/instrument/detector/module/");
        if (!orientation && quarter_turns)
            orientation = DetectorOrientation(
                    master_file->GetOptBool(
                            "/entry/instrument/detector/detectorSpecific/detector_orientation_mirror_y")
                            .value_or(false),
                    quarter_turns.value());
        if (!orientation)
            orientation = ReadModuleOrientation(master_file.get(), NXmxModuleGroup(*master_file, 0));
        detector.ImageOrientation(orientation.value_or(DetectorOrientation()));
        // Sensor thickness/material drive the parallax/absorption model, so take them from the file
        // rather than the DetectorSetup default.
        // Say so when they are absent rather than let the DetectorSetup default stand in silently.
        // The default (320 um Si) is right for every JUNGFRAU and wrong for the 450 um Si and 750 um
        // CdTe sensors this code also reads, and both the angle-dependent efficiency correction and
        // the parallax variance term are computed from these two numbers - so a file that omits them
        // gets a correction derived from an assumption, which the user should be told about. The
        // correction is still applied: a 320 um Si assumption is closer to every real sensor than
        // switching the physics off, and declining would silently disagree with the same data read
        // from a file that does state its sensor.
        if (master_file->Exists("/entry/instrument/detector/sensor_thickness"))
            detector.SensorThickness_um(
                ReadLength_m(*master_file, "/entry/instrument/detector/sensor_thickness") * 1e6);
        else
            Logger("HDF5Reader").Warning("No sensor_thickness in the file; assuming {:.0f} um for the "
                                         "sensor absorption model", detector.GetSensorThickness_um());
        if (master_file->Exists("/entry/instrument/detector/sensor_material"))
            detector.SensorMaterial(master_file->GetString("/entry/instrument/detector/sensor_material"));
        else
            Logger("HDF5Reader").Warning("No sensor_material in the file; assuming {} for the sensor "
                                         "absorption model", detector.GetSensorMaterial());
        // Optional, because a file that states no saturation value anywhere is a real and common
        // thing: an Eiger master links saturation_value into a companion _meta.h5, and a deposited
        // dataset frequently does not include that file, leaving neither the NXmx name nor the
        // DECTRIS one readable. Left unset, DiffractionExperiment::GetSaturationLimit() falls back
        // to the container's own overflow, which is the safe direction - it can only fail to call a
        // pixel saturated, where too LOW a value drops the whole reflection and silently removes the
        // strongest data (see BitDepthImage below). Refusing the file outright is the one option that
        // helps nobody.
        if (master_file->Exists("/entry/instrument/detector/saturation_value")
            || master_file->Exists("/entry/instrument/detector/detectorSpecific/countrate_correction_count_cutoff")) {
            // HDF5 reads a value beyond int64 (2e32 written as a float) as INT64_MAX, which one more would
            // overflow. JFJochHDF5Reader::ReadFile brings a value beyond the stored pixels down to their most.
            const int64_t saturation_value = ReadIntWithLegacyFallback(*master_file,
                    "/entry/instrument/detector/saturation_value",
                    "/entry/instrument/detector/detectorSpecific/countrate_correction_count_cutoff");
            detector.SaturationLimit(saturation_value == INT64_MAX ? INT64_MAX
                                                                   : SaturationLimitFromValue(saturation_value));
        } else
            Logger("HDF5Reader").Warning("The file states no saturation value - neither NXmx saturation_value nor "
                           "the DECTRIS countrate_correction_count_cutoff is readable, which is what "
                           "an Eiger master looks like when its companion _meta.h5 was not kept. No "
                           "pixel will be called saturated; if this detector overloads, its strongest "
                           "reflections will be integrated as if they were valid.");
        // The reader hands every image out as signed int32 whatever the file stored (see PixelSigned
        // below), so that is the container depth the rest of the code has to see. DetectorSetup defaults
        // DECTRIS to 16 bits and GetByteDepthImage() prefers the detector's value over the image
        // format's, so leaving it at the default computed the overflow as a 16-bit one and called every
        // count above 32767 saturated - the integration accept gate then dropped the WHOLE reflection,
        // silently removing the strongest reflections of a strong crystal (measured on a lysozyme set:
        // max accepted pixel 32738 against a declared saturation of 108833). Taking bit_depth_image from
        // the file instead does not work either: it describes an UNSIGNED container, so pairing it with
        // signed pixels halves the range (a 16-bit file capped at 32767, an 8-bit one at 127). The real
        // cap is the file's own saturation_value, set just above.
        detector.BitDepthImage(32);
        detector.MinFrameTime(std::chrono::microseconds(0));
        detector.MinCountTime(std::chrono::microseconds(0));
        detector.ReadOutTime(std::chrono::nanoseconds(0));
        dataset->experiment.Detector(detector);
        // The modules, where the file states two or more NXdetector_module groups. A module the file puts
        // outside its own frames does not describe them (some early JUNGFRAU masters give the corner a
        // mirrored module ends at, not the one it starts from): the image is then one panel, as it is stored.
        DetectorModules modules = ReadNXmxModules(*master_file, detector.GetPixelSize_mm() / 1000.0,
                                                  detector.GetImageOrientation());
        for (const auto &m: modules.Get())
            if (m.x0 < 0 || m.y0 < 0 || m.x0 + m.width > static_cast<int64_t>(image_size_x)
                || m.y0 + m.height > static_cast<int64_t>(image_size_y)) {
                Logger("HDF5Reader").Warning("The detector modules the file states do not fit its {} x {} frames "
                                             "(one covers columns {}-{}, rows {}-{}): they are not used, and the "
                                             "image is read as one panel", image_size_x, image_size_y, m.x0,
                                             m.x0 + m.width - 1, m.y0, m.y0 + m.height - 1);
                modules = {};
                break;
            }
        dataset->experiment.Modules(modules);

        // frame_time is the period between frames, count_time the exposure within one. NXmx requires
        // neither, and a master written outside the DECTRIS toolchain often carries only one of them;
        // each stands in for the other, which for a missing frame_time says "no dead time", the honest
        // reading of a file that does not state one. What is read here is metadata - the one place
        // frame time is divided by is the JUNGFRAU summation, which a dataset read from a DECTRIS-style
        // file never reaches.
        const auto count_time_s = master_file->GetOptFloat("/entry/instrument/detector/count_time");
        const auto frame_time_s = master_file->GetOptFloat("/entry/instrument/detector/frame_time");
        if (count_time_s || frame_time_s) {
            const auto to_ns = [](float s) {
                return std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::duration<float>(s));
            };
            dataset->experiment.FrameTime(to_ns(frame_time_s.value_or(*count_time_s)),
                                          to_ns(count_time_s.value_or(*frame_time_s)));
        } else
            Logger("HDF5Reader").Warning("The file states neither count_time nor frame_time; the frame time "
                                         "is unknown and left at its default");

        if (master_file->Exists("/entry/instrument/detector/calibration")) {
            dataset->calibration_data = master_file->FindLeafs("/entry/instrument/detector/calibration");
            std::sort(dataset->calibration_data.begin(), dataset->calibration_data.end());
        }

        if (image_size_x * image_size_y > 0) {
            // IsDataSet, not Exists: a mask can be an external link into a file that does not hold
            // it, which a deposition shipping no mask at all leaves behind. The link is there, so
            // the name exists; only opening it says whether the array does.
            std::vector<uint32_t> mask_tmp;
            // A multichannel master keeps the mask per channel
            const std::string channel_mask = "/entry/instrument/detector/" + first_channel + "_channel/pixel_mask";
            for (const std::string &name: {channel_mask,
                                           std::string("/entry/instrument/detector/pixel_mask"),
                                           std::string("/entry/instrument/detector/detectorSpecific/pixel_mask")}) {
                if (!mask_tmp.empty() || !master_file->IsDataSet(name))
                    continue;
                // A mask of another shape than the frames describes other frames, in whichever
                // orientation it is read. It is left out; a DECTRIS frame marks its gaps itself.
                const auto dim = master_file->GetDimension(name);
                if (dim.size() != 2 || dim[0] != image_size_y || dim[1] != image_size_x) {
                    std::string shape;
                    for (const auto d : dim)
                        shape += (shape.empty() ? "" : " x ") + std::to_string(d);
                    Logger("HDF5Reader").Warning("{} is {} where the frames are {} x {}; it does not describe "
                                                 "them and is not used", name, shape, image_size_y, image_size_x);
                    continue;
                }
                // A mask whose stored bytes do not decode is left out too, rather than the whole file:
                // some 2023 masters hold a compressed mask whose buffer was overwritten before it was
                // written. Their frames carry the error value in the gaps and on the bad pixels. The other
                // names are links to the same array, so they are not tried.
                try {
                    mask_tmp = master_file->ReadVector<uint32_t>(name, {0, 0}, {image_size_y, image_size_x});
                } catch (const JFJochException &e) {
                    Logger("HDF5Reader").Warning("{} cannot be read ({}); it is not used", name, e.what());
                    break;
                }
            }
            if (mask_tmp.empty())
                mask_tmp = std::vector<uint32_t>(image_size_x * image_size_y);
            // A JUNGFRAU file that does not state its modules one by one still marks the gaps between
            // them in its mask: each region clear of the gap bit is one module, placed as imaged. Only for
            // JUNGFRAU - a DECTRIS mask uses the same bit for its gaps, and its modules are not read here.
            std::string detector_upper = detector_name;
            std::transform(detector_upper.begin(), detector_upper.end(), detector_upper.begin(),
                           [](unsigned char c) { return static_cast<char>(std::toupper(c)); });
            if (dataset->experiment.GetModules().empty() && detector_upper.find("JUNGFRAU") != std::string::npos)
                dataset->experiment.Modules(ModulesFromGapMask(mask_tmp, image_size_x, image_size_y));
            dataset->pixel_mask = std::make_shared<const PixelMask>(mask_tmp);
        }

        ReadROIMetadata(*master_file, *dataset);

        // Resolve VDS mapping filenames to absolute paths so the image source's locator only ever
        // deals with real paths, then report the layout to the caller. "." is HDF5's spelling for
        // "the file this dataset is in", not a relative path - a master is allowed to compose its
        // VDS over datasets in ITSELF, which are then external links to the data files. Resolved as
        // a path it became <dir>/. and no image could be opened at all.
        for (auto &m : vds_data_mappings)
            m.filename = (m.filename == ".")
                         ? master_filename
                         : ResolveRelativeToMaster(master_file_directory, m.filename);

        // A data file missing from the archive, or a link of the master's to one: its images are a gap, read
        // as no image as an unreadable legacy data file's are, and said here once rather than failing on
        // each of its images.
        std::vector<std::string> missing_sources;
        size_t missing_images = 0;
        std::erase_if(vds_data_mappings, [&](const HDF5VirtualDatasetMapping &m) {
            const bool there = (m.filename == master_filename) ? master_file->Exists(m.dataset)
                                                               : std::filesystem::exists(m.filename);
            if (!there) {
                missing_sources.push_back(m.filename == master_filename ? m.dataset : m.filename);
                if (m.virtual_start.size() != 4 || m.virtual_start[1] == 0)
                    missing_images += m.virtual_count[0] * m.virtual_block[0];
            }
            return !there;
        });
        if (!missing_sources.empty()) {
            std::string names;
            for (const auto &n : missing_sources)
                names += (names.empty() ? "" : ", ") + n;
            Logger("HDF5Reader").Warning("{} data file(s) of the master are missing: their {} images are left out "
                                         "as gaps - {}", missing_sources.size(), missing_images, names);
        }

        dataset->experiment.ImagesPerTrigger(number_of_images);
        cached_geom = dataset->experiment.GetDiffractionGeometry();

        // A rugnux _process.h5: the reflections were integrated at the geometry above (each image's own correction
        // is relative to it, cached_geom), and merged at the one the pass started from, written beside it. The
        // dataset is that merge's, so --mode scale merges where mx did.
        const std::string merge = "/entry/instrument/detector/detectorSpecific/merge_";
        if (master_file->Exists(merge + "beam_center_x")) {
            dataset->experiment.BeamX_pxl(master_file->GetFloat(merge + "beam_center_x"))
                    .BeamY_pxl(master_file->GetFloat(merge + "beam_center_y"))
                    .PoniRot1_rad(master_file->GetFloat(merge + "poni_rot1"))
                    .PoniRot2_rad(master_file->GetFloat(merge + "poni_rot2"))
                    .PoniRot3_rad(master_file->GetFloat(merge + "poni_rot3"));
            const auto axis = master_file->ReadOptVector<float>(merge + "rotation_axis");
            if (auto gonio = dataset->experiment.GetGoniometer(); gonio && axis.size() == 3)
                dataset->experiment.Goniometer(gonio->Axis(Coord(axis[0], axis[1], axis[2])));
        }

        // Image-index -> original-image-number map (written as /entry/detector/number). When it is a
        // genuine subset/strided selection, keep it so plots and per-image lookups use the original
        // numbering; a plain 0..N-1 sequence is identity and left empty.
        image_to_local_.clear();
        auto numbers = master_file->ReadOptVector<uint64_t>("/entry/detector/number");
        if (numbers.size() == number_of_images) {
            bool identity = true;
            for (size_t i = 0; i < numbers.size(); i++)
                if (numbers[i] != i) { identity = false; break; }
            if (!identity) {
                dataset->source_image_number.assign(numbers.begin(), numbers.end());
                for (size_t i = 0; i < numbers.size(); i++)
                    image_to_local_[static_cast<int64_t>(numbers[i])] = static_cast<int64_t>(i);
            }
        }

        dataset_ = dataset;

        return OpenResult{
            .image_layout = HDF5ImageLocator::Layout{
                .format = format,
                .data_layout = data_layout,
                .master_file = master_file,
                .master_filename = master_filename,
                .legacy_files = std::move(legacy_format_files),
                .images_per_file = images_per_file,
                .vds_mappings = std::move(vds_data_mappings)
            },
            .number_of_images = number_of_images
        };
    } catch (const std::exception &e) {
        master_file = {};
        master_filename.clear();
        number_of_images = 0;
        dataset_.reset();
        cached_geom = DiffractionGeometry{};
        throw;
    }
}

HDF5ImageLocator::Location HDF5MetadataSource::ResolveMeta(int64_t global) const {
    // Per-image metadata is co-located with the pixels for the original file (resolve via the
    // shared image source); for an integrated _process.h5 snapshot it lives in this master at the
    // global index.
    if (image_source_)
        return image_source_->Resolve(global);
    return {master_file, static_cast<uint32_t>(global)};
}

std::optional<int64_t> HDF5MetadataSource::ToLocalIndex(int64_t image_number) const {
    if (image_to_local_.empty())
        return image_number;   // 1:1 source (identity)
    const auto it = image_to_local_.find(image_number);
    if (it == image_to_local_.end())
        return std::nullopt;   // this source does not cover that image
    return it->second;
}

// Reads spot data for a single image from the appropriate HDF5 source.
// master_image / source_image are the logical indices within master_file and
// source_file respectively (identical for NXmxVDS contiguous / integrated;
// differ for NXmxLegacy and NXmxVDS virtual layouts).
// Appends assembled SpotToSave entries to message.spots and fills the
// spot_count* fields; does NOT touch the image pixel data.
static void ReadSpotsFromFiles(HDF5Object &master_file,
                               HDF5Object &source_file,
                               hsize_t master_image,
                               hsize_t source_image,
                               int64_t image_number,
                               const DiffractionGeometry &geom,
                               float plot_d_min_A,
                               DataMessage &message) {
    auto spot_count_opt = ReadElementMasterFirst<uint32_t>(master_file,
                                                           source_file,
                                                           "/entry/MX/nPeaks",
                                                           master_image,
                                                           source_image);
    if (!spot_count_opt.has_value() || spot_count_opt.value() == 0)
        return;

    const size_t spot_count = spot_count_opt.value();

    auto spot_x = ReadVectorMasterFirst<float>(
        master_file, source_file,
        "/entry/MX/peakXPosRaw",
        {master_image, 0}, {source_image, 0}, {1, spot_count}
    );
    auto spot_y = ReadVectorMasterFirst<float>(
        master_file, source_file,
        "/entry/MX/peakYPosRaw",
        {master_image, 0}, {source_image, 0}, {1, spot_count}
    );
    auto spot_intensity = ReadVectorMasterFirst<float>(
        master_file, source_file,
        "/entry/MX/peakTotalIntensity",
        {master_image, 0}, {source_image, 0}, {1, spot_count}
    );

    if (spot_x.size() < spot_count || spot_y.size() < spot_count || spot_intensity.size() < spot_count)
        throw JFJochException(JFJochExceptionCategory::HDF5, "Wrong size of spot dataset");

    auto spot_indexed = ReadVectorMasterFirst<uint8_t>(
        master_file, source_file,
        "/entry/MX/peakIndexed",
        {master_image, 0}, {source_image, 0}, {1, spot_count}
    );
    auto spot_ice = ReadVectorMasterFirst<uint8_t>(
        master_file, source_file,
        "/entry/MX/peakIceRingRes",
        {master_image, 0}, {source_image, 0}, {1, spot_count}
    );
    auto spot_h = ReadVectorMasterFirst<int32_t>(
        master_file, source_file,
        "/entry/MX/peakH",
        {master_image, 0}, {source_image, 0}, {1, spot_count}
    );
    auto spot_k = ReadVectorMasterFirst<int32_t>(
        master_file, source_file,
        "/entry/MX/peakK",
        {master_image, 0}, {source_image, 0}, {1, spot_count}
    );
    auto spot_l = ReadVectorMasterFirst<int32_t>(
        master_file, source_file,
        "/entry/MX/peakL",
        {master_image, 0}, {source_image, 0}, {1, spot_count}
    );

    auto spot_lattice = ReadVectorMasterFirst<int8_t>(
        master_file, source_file,
        "/entry/MX/peakLattice",
        {master_image, 0}, {source_image, 0}, {1, spot_count}
        );

    auto spot_dist_ewald_sphere = ReadVectorMasterFirst<float>(
        master_file, source_file,
        "/entry/MX/peakDistEwaldSphere",
        {master_image, 0}, {source_image, 0}, {1, spot_count}
    );

    // Written only for a detector with a panel table.
    auto spot_panel = ReadVectorMasterFirst<int16_t>(
        master_file, source_file,
        "/entry/MX/peakPanel",
        {master_image, 0}, {source_image, 0}, {1, spot_count}
    );

    message.spots.reserve(message.spots.size() + spot_count);
    for (size_t i = 0; i < spot_count; i++) {
        const auto x = spot_x.at(i);
        const auto y = spot_y.at(i);

        SpotToSave s{
            .x = x,
            .y = y,
            .intensity = spot_intensity.at(i),
            .image = image_number,
            .d_A = geom.PxlToRes(x, y)
        };
        if (spot_indexed.size() > i)
            s.indexed = (spot_indexed.at(i) != 0);
        if (spot_h.size() > i)
            s.h = spot_h.at(i);
        if (spot_k.size() > i)
            s.k = spot_k.at(i);
        if (spot_l.size() > i)
            s.l = spot_l.at(i);
        if (spot_dist_ewald_sphere.size() > i)
            s.dist_ewald_sphere = spot_dist_ewald_sphere.at(i);
        if (spot_ice.size() > i)
            s.ice_ring = (spot_ice.at(i) != 0);
        if (spot_lattice.size() > i)
            s.lattice = spot_lattice.at(i);
        if (spot_panel.size() > i)
            s.panel = spot_panel.at(i);
        message.spots.emplace_back(s);
    }

    if (auto v = ReadElementMasterFirst<uint32_t>(master_file, source_file,
                                                  "/entry/MX/peakCountUnfiltered",
                                                  master_image, source_image); v)
        message.spot_count = v;
    else
        message.spot_count = spot_count_opt;

    message.spot_count_ice_rings = ReadElementMasterFirst<uint32_t>(
        master_file, source_file, "/entry/MX/peakCountIceRingRes", master_image, source_image);
    message.spot_count_low_res = ReadElementMasterFirst<uint32_t>(
        master_file, source_file, "/entry/MX/peakCountLowRes", master_image, source_image);
    message.spot_count_indexed = ReadElementMasterFirst<uint32_t>(
        master_file, source_file, "/entry/MX/peakCountIndexed", master_image, source_image);

    GenerateSpotPlot(message, message.spots, plot_d_min_A);
}

void HDF5MetadataSource::FillPerImage(DataMessage &message, int64_t requested_image,
                                      const std::shared_ptr<const JFJochReaderDataset> &dataset) const {
    const auto local_opt = ToLocalIndex(requested_image);
    if (!local_opt)
        return;   // this metadata source does not cover the requested image
    const int64_t image_number = *local_opt;   // local index into this source (identity for 1:1)

    auto loc = ResolveMeta(image_number);
    auto &source_file = loc.file;
    const uint32_t image_id = loc.local_index;

    const auto master_image = static_cast<hsize_t>(image_number);
    const auto source_image = static_cast<hsize_t>(image_id);

    ReadSpotsFromFiles(*master_file, *source_file, master_image, source_image,
                       requested_image, dataset->experiment.GetDiffractionGeometry(),
                       dataset->experiment.GetDetectorMaxResolution_A(), message);

    if (!dataset->az_int_bin_to_q.empty()) {
        if (dataset->azimuthal_bins == 0) {
            message.az_int_profile = ReadVectorMasterFirst<float>(
                *master_file,
                *source_file,
                "/entry/azint/image",
                {master_image, 0},
                {source_image, 0},
                {1, dataset->az_int_bin_to_q.size()}
            );
        } else {
            message.az_int_profile = ReadVectorMasterFirst<float>(
                *master_file,
                *source_file,
                "/entry/azint/image",
                {master_image, 0, 0},
                {source_image, 0, 0},
                {1, dataset->azimuthal_bins, dataset->q_bins}
            );
        }
    }
    if (dataset->integrated_reflections.size() > image_number)
        message.integrated_reflections = static_cast<int64_t>(std::lround(
            dataset->integrated_reflections.at(image_number)));
    if (dataset->resolution_estimate.size() > image_number)
        message.resolution_estimate = dataset->resolution_estimate[image_number];
    if (dataset->indexing_result.size() > image_number)
        message.indexing_result = dataset->indexing_result[image_number];
    if (dataset->indexing_lattice_count.size() > image_number)
        message.indexing_lattice_count = dataset->indexing_lattice_count[image_number];
    if (dataset->bkg_estimate.size() > image_number)
        message.bkg_estimate = dataset->bkg_estimate[image_number];
    if (dataset->pixel_sum.size() > image_number)
        message.pixel_sum = dataset->pixel_sum[image_number];
    if (dataset->xfel_pulse_id.size() > image_number)
        message.xfel_pulse_id = dataset->xfel_pulse_id[image_number];
    if (dataset->xfel_event_code.size() > image_number)
        message.xfel_event_code = dataset->xfel_event_code[image_number];
    if (dataset->storage_cell.size() > image_number)
        message.storage_cell = dataset->storage_cell[image_number];
    // NaN is how the file stores a frame with no value; the optional must come back absent, not
    // carrying a NaN, because absence is the CANNOT-SAY trigger state and a value is not.
    if (dataset->spindle_blind_fraction.size() > image_number
        && std::isfinite(dataset->spindle_blind_fraction[image_number]))
        message.spindle_blind_fraction = dataset->spindle_blind_fraction[image_number];
    if (dataset->ice_ring_score.size() > image_number)
        message.ice_ring_score = dataset->ice_ring_score[image_number];
    if (dataset->efficiency.size() > image_number)
        message.image_collection_efficiency = dataset->efficiency[image_number];
    if (dataset->profile_radius.size() > image_number)
        message.profile_radius = dataset->profile_radius[image_number];
    if (dataset->mosaicity_deg.size() > image_number)
        message.mosaicity_deg = dataset->mosaicity_deg[image_number];
    if (dataset->b_factor.size() > image_number)
        message.b_factor = dataset->b_factor[image_number];
    if (dataset->image_scale_factor.size() > image_number)
        message.image_scale_factor = dataset->image_scale_factor[image_number];
    if (dataset->image_scale_cc.size() > image_number)
        message.image_scale_cc = dataset->image_scale_cc[image_number];
    if (dataset->indexing_result.size() > image_number
        && dataset->indexing_result[image_number] != 0
        && (master_file->Exists("/entry/MX/latticeIndexed") ||
            source_file->Exists("/entry/MX/latticeIndexed"))) {
        std::vector<float> tmp = ReadVectorMasterFirst<float>(
            *master_file,
            *source_file,
            "/entry/MX/latticeIndexed",
            {master_image, 0},
            {source_image, 0},
            {1, 9}
        );

        if (tmp.size() == 9)
            message.indexing_lattice = ApplyReindex(CrystalLattice(tmp), dataset->reindex_matrix);

        std::optional<std::string> lattice;
        if (master_file->Exists("/entry/MX/bravaisLattice"))
            lattice = master_file->ReadElement<std::string>("/entry/MX/bravaisLattice", image_number);
        else
            lattice = source_file->ReadElement<std::string>("/entry/MX/bravaisLattice", image_id);

        std::optional<uint32_t> niggli_opt;
        if (master_file->Exists("/entry/MX/niggli_class"))
            niggli_opt = master_file->ReadElement<uint32_t>("/entry/MX/niggli_class", image_number);
        else if (master_file->Exists("/entry/MX/niggliClass"))
            niggli_opt = master_file->ReadElement<uint32_t>("/entry/MX/niggliClass", image_number);
        else if (source_file->Exists("/entry/MX/niggli_class"))
            niggli_opt = source_file->ReadElement<uint32_t>("/entry/MX/niggli_class", image_id);
        else if (source_file->Exists("/entry/MX/niggliClass"))
            niggli_opt = source_file->ReadElement<uint32_t>("/entry/MX/niggliClass", image_id);

        if (lattice && !lattice->empty()) {
            auto symm_info = parse_bravais_lattice(lattice.value());

            message.lattice_type = LatticeMessage{
                .centering = symm_info.second,
                .niggli_class = static_cast<int64_t>(niggli_opt.value_or(0)),
                .crystal_system = symm_info.first,
            };
        }
    }

    const std::string master_reflection_group_name = fmt::format("/entry/reflections/image_{:06d}", image_number);
    const std::string source_reflection_group_name = fmt::format("/entry/reflections/image_{:06d}", image_id);

    if (!ReadReflectionsFromTable(*master_file, image_number, message.reflections, dataset->reindex_matrix)
        && !ReadReflectionsFromGroup(*master_file, master_reflection_group_name, message.reflections,
                                     dataset->reindex_matrix)
        && !ReadReflectionsFromTable(*source_file, image_id, message.reflections, dataset->reindex_matrix))
        ReadReflectionsFromGroup(*source_file, source_reflection_group_name, message.reflections,
                                 dataset->reindex_matrix);
    if (!message.reflections.empty()) {
        CalcISigma(message);
        CalcWilsonBFactor(message, !message.b_factor.has_value());
    }
}


// The direction the scan axis at `path` turns about at frame `frame`: its own direction `dir` (the file's vector,
// or its opposite for angles stored decreasing) carried by every rotation it depends on, each at its value for
// that frame - on a kappa head a phi scan turns about phi as omega and kappa hold it. NXmx states each vector in
// the frame of the transformation it depends on, so the raw vector is the axis only where every parent stands at
// zero. Empty where no rotation in the chain turns. Rotations only: an offset or a translation moves where the
// axis is, not which way it points.
static std::optional<Coord> ComposedScanAxis(HDF5Object &file, const std::string &path, size_t frame, Coord dir) {
    HDF5DataSet own(file, path);
    bool turned = false;
    std::set<std::string> seen;
    std::string node = NXmxDependsOn(own, path);
    while (!node.empty() && file.IsDataSet(node) && seen.insert(node).second) {
        HDF5DataSet parent(file, node);
        const std::string current = node;
        node = NXmxDependsOn(parent, current);
        if (!parent.AttrExists("transformation_type") || !parent.AttrExists("vector")
                || parent.ReadAttrStr("transformation_type") != "rotation")
            continue;
        std::vector<double> value;
        parent.ReadVector(value);
        const auto pv = parent.ReadAttrVec("vector");
        if (value.empty() || pv.size() != 3)
            continue;
        const double angle = value[std::min(frame, value.size() - 1)];
        if (angle == 0.0)
            continue;
        const bool radians = parent.AttrExists("units") && (parent.ReadAttrStr("units") == "rad");
        dir = RotMatrix(static_cast<float>(radians ? angle : angle * PI / 180.0), Coord(pv[0], pv[1], pv[2])) * dir;
        turned = true;
    }
    if (!turned)
        return {};
    return dir;
}

// The scans of the sweep, from every per-frame rotation array of the goniometer group. A scan ends where any of
// them leaves its ramp - the scan axis jumps or turns back, or an axis held still steps to a new value - by more
// than half a step of the scan axis: one master can hold two 180 deg omega scans at two chi, and read as one ramp
// from its first two angles, every frame after the first scan stands at an angle it was not taken at. Each scan
// takes its own ramp from its first two frames. A file of one scan keeps `axis` as it is, with its direction
// composed through the sample's depends_on chain (ComposedScanAxis); each scan of several is composed at the
// values its parked axes hold for it.
void HDF5MetadataSource::ReadScans(JFJochReaderDataset &dataset, const std::string &group, const GoniometerAxis &axis) {
    // GoniometerAxis keeps its name in lower case; the file's own spelling ("Omega") is what opens the dataset
    // and keys the arrays below.
    std::string axis_leaf = axis.GetName();
    for (const auto &name: master_file->FindLeafs(group)) {
        std::string lower = name;
        std::ranges::transform(lower, lower.begin(), [](unsigned char c) { return std::tolower(c); });
        if (lower == axis.GetName())
            axis_leaf = name;
    }
    const std::string axis_path = group + "/" + axis_leaf;
    const size_t lead = leading_missing_images_;
    std::map<std::string, std::vector<double>> arrays;
    // NXmx tags its rotations; the legacy goniometer group tags nothing and holds only angles (its AXIS_end
    // arrays follow their axis, the other companions are single values).
    const bool legacy_group = (group != "/entry/sample/transformations");
    for (const auto &name: master_file->FindLeafs(group)) {
        const std::string path = group + "/" + name;
        if (!master_file->IsDataSet(path))
            continue;
        HDF5DataSet ds(*master_file, path);
        if (!legacy_group && (!ds.AttrExists("transformation_type") || ds.ReadAttrStr("transformation_type") != "rotation"))
            continue;
        std::vector<double> v;
        ds.ReadVector(v);
        if (v.size() > lead + 1)
            arrays[name] = v;
    }
    const auto composed = [&](size_t frame, const Coord &dir) {
        return ComposedScanAxis(*master_file, axis_path, frame, dir).value_or(dir);
    };

    std::vector<size_t> first{0};
    if (arrays.contains(axis_leaf)) {
        const auto &a = arrays[axis_leaf];
        const size_t n = std::min<size_t>(number_of_images, a.size() - lead);
        const double half_step = std::fabs(a[lead + 1] - a[lead]) / 2.0;
        std::map<std::string, double> step;
        for (size_t i = 1; i < n; i++) {
            const bool ramp_start = (i == first.back() + 1);
            for (const auto &[name, v]: arrays) {
                if (lead + i >= v.size())
                    continue;
                const double advance = v[lead + i] - v[lead + i - 1];
                if (ramp_start)
                    step[name] = advance;
                else if (std::fabs(advance - step[name]) > half_step) {
                    first.push_back(i);
                    break;
                }
            }
        }
        first.push_back(n);
    }

    if (first.size() <= 2) {
        // A parent that turns the axis about itself (phi on omega -90 with kappa at 0) leaves it where it was, but
        // for the rounding of the rotation: the file's own vector is kept then.
        const Coord dir = composed(lead, axis.GetAxis()), raw = axis.GetAxis();
        const double angle_deg = std::acos(std::clamp(static_cast<double>(dir * raw) / (dir.Length() * raw.Length()),
                                                      -1.0, 1.0)) * 180.0 / PI;
        if (angle_deg > 0.01) {
            Logger("HDF5Reader").Info("Rotation axis {} composed through the axes it depends on: ({:.4f}, {:.4f}, {:.4f}), "
                                      "{:.1f} deg from its own vector", axis.GetName(), dir.x, dir.y, dir.z, angle_deg);
            dataset.experiment.Goniometer(GoniometerAxis(axis).Axis(dir));
        }
        return;
    }

    const auto &a = arrays[axis_leaf];
    // ReadAxis hands angles stored decreasing on as increasing about the opposite axis, and so does each scan here:
    // `file_dir` is the file's own vector, `file_sign` undoes ReadAxis's turn of it.
    const double file_sign = a[1] < a[0] ? -1.0 : 1.0;
    const Coord file_dir = axis.GetAxis() * static_cast<float>(file_sign);
    Logger("HDF5Reader").Info("The file holds {} rotation scans about {}:", first.size() - 1, axis.GetName());
    for (size_t k = 0; k + 1 < first.size(); k++) {
        const size_t s = first[k], images = first[k + 1] - s;
        double start = a[lead + s];
        double incr = images > 1 ? a[lead + s + 1] - start : file_sign * axis.GetIncrement_deg();
        const double sign = incr < 0.0 ? -1.0 : 1.0;
        start *= sign;
        incr *= sign;
        GoniometerAxis g(axis.GetName(), static_cast<float>(start - incr * static_cast<double>(s)),
                         static_cast<float>(incr), composed(lead + s, file_dir * static_cast<float>(sign)),
                         axis.GetHelicalStep());
        g.ScreeningWedge(axis.GetScreeningWedge());
        JFJochReaderScan scan{static_cast<int64_t>(s), static_cast<int64_t>(images), g, {}};
        std::string parked;
        for (const auto &[name, v]: arrays)
            if (name != axis_leaf && lead + s < v.size()) {
                scan.parked_deg[name] = v[lead + s];
                parked += fmt::format(", {} {:.2f}", name, v[lead + s]);
            }
        const Coord dir = g.GetAxis();
        Logger("HDF5Reader").Info("  scan {}: images {}-{}, {:.2f} deg + {:.4f} deg per image, axis ({:.4f}, {:.4f}, "
                                  "{:.4f}){}", k + 1, s, s + images - 1, start, incr, dir.x, dir.y, dir.z, parked);
        dataset.scans.push_back(scan);
    }
    dataset.experiment.Goniometer(dataset.scans.front().goniometer);
}

std::optional<GoniometerAxis> HDF5MetadataSource::ReadAxis(HDF5Object *file, const std::string &name,
                                                           const std::string &group) {
    std::string dname = group + "/" + name;

    // Not a dataset, not an axis: a hybrid file keeps a bare subgroup here for the direction alone.
    if (!file->IsDataSet(dname))
        return {};


    HDF5DataSet dataset(*file, dname);
    std::vector<double> angle;
    dataset.ReadVector(angle);

    if (angle.empty())
        return {};

    // Not everything in the group is an axis. The writer's own AXISNAME_end and the two rotation
    // width scalars carry only units, and a file from anywhere else may hold whatever it likes.
    // Missing attribute means "not a transformation", so skip it rather than throwing: the search
    // for the goniometer walks every leaf and only stops early on an axis that turns, so a master
    // whose axis was stationary reached omega_end and could not be opened at all.
    // NXmx tags every axis; DECTRIS firmware 1.x tagged none of them, so absence has to mean two
    // different things depending on the layout. In a transformations group it means "not an axis"
    // (the writer's own AXISNAME_end and the rotation-width scalars live there and carry only units),
    // and skipping is right. In the legacy goniometer group EVERY leaf is an axis and none is tagged,
    // so skipping there would find no goniometer at all and the sweep would be read as stills.
    const bool legacy_group = (group != "/entry/sample/transformations");
    if (dataset.AttrExists("transformation_type")) {
        if (dataset.ReadAttrStr("transformation_type") != "rotation")
            return {};
    } else if (!legacy_group) {
        return {};
    } else {
        // The same companion datasets, recognised by name because there is no tag to go on. In the
        // legacy layout each axis NAME carries five of them - AXIS_end, _start, _increment,
        // _range_average, _range_total - and only the bare name is the axis itself. Matching the
        // suffix rather than "contains an underscore" keeps a genuine two_theta axis readable.
        static const char *const companions[] = {"_end", "_start", "_increment",
                                                 "_range_average", "_range_total"};
        for (const char *suffix: companions)
            if (name.size() > strlen(suffix)
                    && name.compare(name.size() - strlen(suffix), strlen(suffix), suffix) == 0)
                return {};
    }

    std::vector<double> end = file->ReadOptVector<double>(dname + "_end");

    // A single value, or every value the same, is a stationary axis: it says where the head was
    // rather than that anything turned. Increment 0 is the honest description of that, and
    // GoniometerAxis::IsScanning is what separates it from a sweep.
    double incr = (angle.size() < 2) ? 0.0 : angle[1] - angle[0];
    // The sweep starts at the first frame the data files hold.
    double start = leading_missing_images_ < angle.size() ? angle[leading_missing_images_]
                                                          : angle[0] + incr * static_cast<double>(leading_missing_images_);

    std::vector<double> axis_vec;
    if (dataset.AttrExists("vector")) {
        axis_vec = dataset.ReadAttrVec("vector");
    } else if (legacy_group) {
        // The angles carry no direction here, but a hybrid file still states one next door: an
        // NXmx-shaped subgroup /entry/sample/transformations/AXIS, holding the vector attribute
        // and no angles. That is the file speaking, so it beats the assumption below.
        const std::string nxmx_axis = "/entry/sample/transformations/" + name;
        if (file->Exists(nxmx_axis) && !file->IsDataSet(nxmx_axis)) {
            HDF5Group nxmx_group(*file, nxmx_axis);
            if (nxmx_group.AttrExists("vector"))
                axis_vec = nxmx_group.ReadAttrVec("vector");
        }
        if (axis_vec.empty()) {
            // Firmware 1.x stored no direction at all. Assume the one every DECTRIS master since has
            // written, and say so - a wrong guess here does not index, so it is visible rather than
            // silent, and the rotation first pass will try the opposite sign anyway.
            axis_vec = {-1.0, 0.0, 0.0};
            Logger("HDF5Reader").Warning("{} carries no axis direction (pre-NXmx layout); assuming "
                                         "(-1,0,0), the direction current DECTRIS masters write", dname);
        }
    } else {
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              dname + " has no vector attribute");
    }

    if (axis_vec.size() != 3)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              dname + " Vector must have 3 elements");

    // Angles stored decreasing are the same sweep about the opposite axis with the angles increasing, and
    // that is how it is handed on (as imgcif::SweepAxis does): what follows takes a sweep to turn forwards.
    const double sign = incr < 0.0 ? -1.0 : 1.0;
    Coord axis(axis_vec[0], axis_vec[1], axis_vec[2]);
    GoniometerAxis g_axis(name, sign * start, sign * incr, axis * static_cast<float>(sign), {});
    if (!end.empty())
        g_axis.ScreeningWedge(sign * (end[0] - angle[0]));

    return g_axis;
}

CompressedImage HDF5MetadataSource::ReadCalibration(std::vector<uint8_t> &tmp, const std::string &name) const {
    std::vector<hsize_t> start = {0, 0};
    if (!master_file)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid, "Master file not loaded");
    if (!master_file->Exists("/entry/instrument/detector/calibration/" + name))
        throw JFJochException(JFJochExceptionCategory::HDF5, "Calibration dataset not found");

    HDF5DataSet dataset(*master_file, "/entry/instrument/detector/calibration/" + name);
    HDF5DataSpace dataspace(dataset);
    HDF5DataType datatype(dataset);
    HDF5Dcpl dcpl(dataset);

    if (dataspace.GetNumOfDimensions() != 2)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              "Calibration dataset must be 2D");

    auto dim = dataspace.GetDimensions();

    CompressionAlgorithm algorithm = CompressionAlgorithm::NO_COMPRESSION;
    dataset.ReadVectorToU8(tmp, start, {dim[0], dim[1]});
    algorithm = CompressionAlgorithm::NO_COMPRESSION;

    return {
        tmp, dim[1], dim[0],
        CalcImageMode(datatype.GetElemSize(), datatype.IsFloat(), datatype.IsSigned()),
        algorithm
    };
}


std::vector<IntegrationOutcome> HDF5MetadataSource::ReadReflections(size_t start_image,
                                                                   std::optional<size_t> end_image,
                                                                   bool stills, ReflectionArena *arena,
                                                                   bool as_written) const {
    if (start_image >= number_of_images)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              "start_image must be less than number_of_images");

    const size_t end_image_val = end_image.value_or(number_of_images - 1);

    if (end_image_val < start_image)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              "end_image must be greater or equal to start_image if provided");

    if (end_image_val >= number_of_images)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              "end_image must be less than number_of_images");

    if (!master_file)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              "Cannot read reflections if file not loaded");

    std::vector<IntegrationOutcome> ret(end_image_val - start_image + 1);

    // Where the master has /entry/reflections, it says where each image's reflections are: in itself (a
    // self-contained _process.h5: a table, or one group per indexed image), or - the master of a multi-file
    // run - by an external link to the image's group in a data file. An image it does not name has none;
    // never fall back to the source pixel files a _process.h5 links to (which may be absent, and never hold
    // its reflections). A master without /entry/reflections (NXmxLegacy, or files of other writers) leaves
    // them in the source data file of each image, at the image's number there.
    const bool master_reflections_authoritative = master_file->Exists("/entry/reflections");

    // Everything below comes out in the setting of the dataset's unit cell and space group, not in the
    // setting it was written in (see ApplyReindex) - unless it is asked for as written.
    const std::optional<std::array<int32_t, 9>> reindex =
            as_written ? std::nullopt : dataset_->reindex_matrix;

    // Where this master holds the reflections, its per-image mosaicity, beam-centre corrections and lattices are
    // read whole, once.
    std::vector<float> master_mosaicity, master_lattices, master_beam_corr_x, master_beam_corr_y;
    if (master_reflections_authoritative) {
        try {
            master_mosaicity = master_file->ReadOptVector<float>("/entry/MX/mosaicity");
            master_beam_corr_x = master_file->ReadOptVector<float>("/entry/MX/beam_corr_x");
            master_beam_corr_y = master_file->ReadOptVector<float>("/entry/MX/beam_corr_y");
        } catch (...) {
        }
        try {
            if (master_file->Exists("/entry/MX/latticeIndexed")) {
                const auto dim = master_file->GetDimension("/entry/MX/latticeIndexed");
                if (dim.size() == 2 && dim[1] == 9)
                    master_lattices = master_file->ReadVector<float>("/entry/MX/latticeIndexed", {0, 0}, dim);
            }
        } catch (...) {
        }
    }

    // The files holding a reflection table, with the images to read from each: read at the end, in large reads.
    std::map<std::shared_ptr<HDF5ReadOnlyFile>, std::vector<TableImage>> table_images;
    std::map<std::shared_ptr<HDF5ReadOnlyFile>, bool> has_table;
    auto HasTable = [&](const std::shared_ptr<HDF5ReadOnlyFile> &file) {
        auto it = has_table.find(file);
        if (it == has_table.end())
            it = has_table.emplace(file, HasReflectionTable(*file)).first;
        return it->second;
    };
    // The image's reflections from the file: its table where it has one, otherwise the image's group.
    auto ReadFrom = [&](const std::shared_ptr<HDF5ReadOnlyFile> &file, size_t image_in_file,
                        IntegrationOutcome &outcome) {
        if (HasTable(file)) {
            table_images[file].push_back({image_in_file, &outcome});
            return;
        }
        const std::string group = fmt::format("/entry/reflections/image_{:06d}", image_in_file);
        if (stills)
            ReadReflectionsFromGroup(*file, group, outcome.stills, reindex);
        else
            ReadReflectionsFromGroup(*file, group, outcome.reflections, reindex);
    };
    // The data files the master's links point to, each opened once.
    std::map<std::string, std::shared_ptr<HDF5ReadOnlyFile>> linked_files;
    const std::string master_directory = std::filesystem::path(master_filename).parent_path().string();

    for (size_t img = start_image; img <= end_image_val; img++) {
        IntegrationOutcome &outcome = ret[img - start_image];

        // Generic (non-image-specific) detector geometry from experiment setup.
        outcome.geom = cached_geom;

        if (master_reflections_authoritative) {
            const std::string refl_group = fmt::format("/entry/reflections/image_{:06d}", img);
            if (HasTable(master_file))
                ReadFrom(master_file, img, outcome);
            else if (master_file->IsExternalLink(refl_group)) {
                // Read from the data file itself: its table where it has one (and through the link only the
                // image's number in that file is known), its group otherwise.
                const auto [linked_file, path] = master_file->GetLinkedTarget(refl_group);
                auto &file = linked_files[linked_file];
                if (!file)
                    file = std::make_shared<HDF5ReadOnlyFile>(ResolveRelativeToMaster(master_directory, linked_file));
                ReadFrom(file, std::stoul(path.substr(path.rfind('_') + 1)), outcome);
            } else
                ReadFrom(master_file, img, outcome);
            // NaN is how the file says the image had none.
            if (img < master_mosaicity.size() && std::isfinite(master_mosaicity[img]))
                outcome.mosaicity_deg = master_mosaicity[img];
            // The beam centre the image was integrated at, where it refined one of its own (IndexAndRefine): the
            // run's, less the correction stored for the image.
            if (img < master_beam_corr_x.size() && img < master_beam_corr_y.size()
                && std::isfinite(master_beam_corr_x[img]) && std::isfinite(master_beam_corr_y[img]))
                outcome.geom.BeamX_pxl(cached_geom.GetBeamX_pxl() - master_beam_corr_x[img])
                        .BeamY_pxl(cached_geom.GetBeamY_pxl() - master_beam_corr_y[img]);
            if (master_lattices.size() >= 9 * (img + 1))
                outcome.latt = ApplyReindex(CrystalLattice(std::vector<float>(master_lattices.begin() + 9 * img,
                                                                              master_lattices.begin() + 9 * (img + 1))),
                                            reindex);
            continue;
        }

        // A legacy dataset: per-image reflections and MX metadata are co-located with the pixels, in the
        // source data file at the source-local index.
        const auto loc = ResolveMeta(static_cast<int64_t>(img));
        HDF5ReadOnlyFile *meta_file = loc.file.get();
        const size_t meta_image_id = loc.local_index;

        // ── reflections ──────────────────────────────────────────────────────
        ReadFrom(loc.file, meta_image_id, outcome);

        // ── per-image mosaicity ───────────────────────────────────────────────
        if (meta_file->Exists("/entry/MX/mosaicity")) {
            try {
                // NaN is how the file says the image had none.
                const auto mos = meta_file->ReadElement<float>("/entry/MX/mosaicity", meta_image_id);
                if (mos && std::isfinite(*mos))
                    outcome.mosaicity_deg = mos;
            } catch (...) {
            }
        }

        // ── indexed lattice (stored as 9-element row-major matrix) ────────────
        if (meta_file->Exists("/entry/MX/latticeIndexed")) {
            try {
                auto lattice_vec = meta_file->ReadOptVector<float>(
                    "/entry/MX/latticeIndexed", {meta_image_id, 0}, {1, 9});
                if (lattice_vec.size() == 9)
                    outcome.latt = ApplyReindex(CrystalLattice(lattice_vec), reindex);
            } catch (...) {
            }
        }
    }
    for (const auto &[file, images] : table_images)
        ReadReflectionTable(*file, images, stills, reindex, arena);
    return ret;
}

std::optional<size_t> HDF5MetadataSource::ReflectionCount() const {
    if (!master_file || !HasReflectionTable(*master_file))
        return std::nullopt;
    size_t n = 0;
    for (const uint32_t c : master_file->ReadVector<uint32_t>("/entry/reflections/image_reflection_count"))
        n += c;
    return n;
}

std::vector<SpotToSave> HDF5MetadataSource::ReadSpots(int64_t requested_image) const {
    if (requested_image < 0)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
            "image number must be non-negative");

    const auto local_opt = ToLocalIndex(requested_image);
    if (!local_opt)
        return {};   // this (subset) source does not cover the requested image
    const int64_t image = *local_opt;

    if (image >= number_of_images)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              "image must be less than number_of_images");

    if (!master_file)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              "Cannot read spots if file not loaded");

    // Per-image spot/MX data, resolved the same way as the pixels (or in our own master at the
    // local index for an integrated _process.h5 snapshot).
    const auto loc = ResolveMeta(image);
    HDF5Object *meta_file = loc.file.get();
    const size_t meta_image_id = loc.local_index;

    DataMessage tmp_message;
    tmp_message.number = requested_image;

    ReadSpotsFromFiles(*master_file, *meta_file,
                       image, meta_image_id,
                       requested_image,
                       cached_geom,
                       dataset_ ? dataset_->experiment.GetDetectorMaxResolution_A() : 0.0f,
                       tmp_message);

    return tmp_message.spots;
}

bool HDF5MetadataSource::HasSpots() const {
    // Stored spots (jungfraujoch spot finding) live under /entry/MX; a plain DECTRIS file has none,
    // so ReadSpots would silently return nothing and the caller must find them itself. ReadSpots
    // reads /entry/MX/nPeaks master-first-then-source, so check both: the integrated _process.h5
    // keeps it in the master, while a VDS/legacy dataset keeps the per-image arrays in the data file.
    if (!master_file || number_of_images == 0)
        return false;
    if (master_file->Exists("/entry/MX/nPeaks"))
        return true;
    const auto loc = ResolveMeta(0);
    return loc.file && loc.file->Exists("/entry/MX/nPeaks");
}
