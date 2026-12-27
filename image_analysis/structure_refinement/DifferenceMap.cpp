// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "DifferenceMap.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <numeric>
#include <unordered_map>

#include <gemmi/asudata.hpp>
#include <gemmi/blob.hpp>
#include <gemmi/fourier.hpp>
#include <gemmi/neighbor.hpp>
#include <gemmi/stats.hpp>

#include "spdlog/fmt/fmt.h"

#include "../../common/JFJochException.h"
#include "../../common/JFJochMath.h"
#include "ModelFFT.h"

namespace {
    constexpr size_t SCALE_SHELLS = 20;            // F_light is scaled to F_ref in this many equal-count shells
    constexpr double PEAK_FLOOR_SIGMA = 3.0;       // the peaks looked for, of either sign
    constexpr size_t MAX_DIFFERENCE_PEAKS = 10;    // of each sign

    long HklKey(const gemmi::Miller &h) {
        return (h[0] + 512L) * 1048576 + (h[1] + 512L) * 1024 + (h[2] + 512L);
    }

    // The peaks of `map` (in sigma) of at least PEAK_FLOOR_SIGMA, each symmetry copy once, strongest first, with
    // the model's atom nearest to each.
    std::vector<DifferencePeak> Peaks(const gemmi::Grid<float> &map, gemmi::Model &model, double sign) {
        gemmi::BlobCriteria criteria;
        criteria.cutoff = PEAK_FLOOR_SIGMA;
        criteria.min_volume = 0.0;
        criteria.min_score = 0.0;
        criteria.min_peak = PEAK_FLOOR_SIGMA;
        std::vector<gemmi::Blob> blobs = gemmi::find_blobs_by_flood_fill(map, criteria);
        std::sort(blobs.begin(), blobs.end(), [](const gemmi::Blob &x, const gemmi::Blob &y) {
            return x.peak_value > y.peak_value;
        });
        if (blobs.size() > MAX_DIFFERENCE_PEAKS)
            blobs.resize(MAX_DIFFERENCE_PEAKS);

        gemmi::UnitCell cell = map.unit_cell;
        cell.set_cell_images_from_spacegroup(map.spacegroup);
        gemmi::NeighborSearch ns(model, cell, 5.0);
        ns.populate(false);
        std::vector<DifferencePeak> out;
        for (const gemmi::Blob &b: blobs) {
            DifferencePeak p;
            p.pos = b.peak_pos;
            p.sigma = sign * b.peak_value;
            p.nearest_atom_distance = INFINITY;
            // the copy of the peak beside the atom nearest to it
            if (gemmi::NeighborSearch::Mark *mark = ns.find_nearest_atom(b.peak_pos, 12.0)) {
                const gemmi::CRA cra = mark->to_cra(model);
                const gemmi::NearestImage im = cell.find_nearest_image(cra.atom->pos, b.peak_pos, gemmi::Asu::Any);
                p.pos = cell.find_nearest_pbc_position(cra.atom->pos, b.peak_pos, im.sym_idx);
                p.nearest_atom_distance = p.pos.dist(cra.atom->pos);
                p.nearest_atom = fmt::format("{} {} {}{}", cra.atom->name, cra.residue->name, cra.chain->name,
                                             cra.residue->seqid.str());
            }
            out.push_back(p);
        }
        return out;
    }
}

DifferenceMapResult IsomorphousDifferenceMap(const std::vector<MergedReflection> &light,
                                             const std::vector<MergedReflection> &reference,
                                             const MtzTable &reference_maps, const gemmi::Structure &model,
                                             float wavelength_A) {
    const gemmi::SpaceGroup *sg = gemmi::find_spacegroup_by_name(reference_maps.space_group_name);
    if (sg == nullptr)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              "Unknown space group of the reference maps: " + reference_maps.space_group_name);
    const UnitCell &uc = reference_maps.unit_cell;
    const gemmi::UnitCell cell(uc.a, uc.b, uc.c, uc.alpha, uc.beta, uc.gamma);
    const gemmi::ReciprocalAsu asu(sg);
    const gemmi::GroupOps gops = sg->operations();
    const auto key = [&](int h, int k, int l) { return HklKey(asu.to_asu({{h, k, l}}, gops).first); };

    // The model's phases, by reflection
    const auto column = [&](const char *label) -> const std::vector<float> & {
        for (const auto &c: reference_maps.columns)
            if (c.label == label)
                return c.values;
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              std::string("The reference maps have no column ") + label);
    };
    const auto &mh = column("H"), &mk = column("K"), &ml = column("L"), &phic = column("PHIC");
    std::unordered_map<long, float> phase;
    for (size_t i = 0; i < mh.size(); i++)
        phase.emplace(key(std::lround(mh[i]), std::lround(mk[i]), std::lround(ml[i])), phic[i]);

    // F of each reflection as its Friedel mean by inverse variance, as the merged output's F (WriteReflections): an
    // anomalous merge has a row per Bijvoet mate, and a mate measured without its partner stands alone.
    const auto friedel_mean = [&](const std::vector<MergedReflection> &merge) {
        std::unordered_map<long, std::pair<double, double>> sum;   // sum of w F and of w, w = 1 / sigma_F^2
        for (const auto &r: merge)
            if (std::isfinite(r.F) && r.sigmaF > 0) {
                const double w = 1.0 / (static_cast<double>(r.sigmaF) * r.sigmaF);
                auto &[wf, sw] = sum[key(r.h, r.k, r.l)];
                wf += w * r.F;
                sw += w;
            }
        std::unordered_map<long, double> f;
        for (const auto &[k, s]: sum)
            f.emplace(k, s.first / s.second);
        return f;
    };

    // The reflections both merges and the phases hold
    const std::unordered_map<long, double> f_ref = friedel_mean(reference), f_light = friedel_mean(light);
    struct Term {
        gemmi::Miller hkl;
        double d, f_light, f_ref, phi_deg;
    };
    std::vector<Term> terms;
    std::unordered_map<long, bool> taken;
    for (const auto &r: light) {
        const gemmi::Miller h = asu.to_asu({{r.h, r.k, r.l}}, gops).first;
        const long k = HklKey(h);
        const auto f = f_light.find(k);
        const auto ref = f_ref.find(k);
        const auto phi = phase.find(k);
        if (f == f_light.end() || ref == f_ref.end() || phi == phase.end() || !taken.emplace(k, true).second)
            continue;
        terms.push_back({h, cell.calculate_d(h), f->second, ref->second, phi->second});
    }
    if (terms.size() < SCALE_SHELLS)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              "Too few reflections common to the two merges for a difference map");

    // F_light onto F_ref's scale, shell by shell
    std::sort(terms.begin(), terms.end(), [](const Term &a, const Term &b) {
        return a.d != b.d ? a.d > b.d : a.hkl < b.hkl;   // a full order: the shells do not depend on the input's
    });
    for (size_t s = 0; s < SCALE_SHELLS; s++) {
        const size_t begin = terms.size() * s / SCALE_SHELLS, end = terms.size() * (s + 1) / SCALE_SHELLS;
        double sum_light = 0, sum_ref = 0;
        for (size_t i = begin; i < end; i++) {
            sum_light += terms[i].f_light;
            sum_ref += terms[i].f_ref;
        }
        const double k = sum_light > 0 ? sum_ref / sum_light : 1.0;
        for (size_t i = begin; i < end; i++)
            terms[i].f_light *= k;
    }

    DifferenceMapResult out;
    out.reflections = terms.size();
    out.d_min = terms.back().d;
    double sum_diff = 0, sum_ref = 0;
    gemmi::AsuData<std::complex<float>> coef;
    coef.unit_cell_ = cell;
    coef.spacegroup_ = sg;
    for (const Term &t: terms) {
        const double delta = t.f_light - t.f_ref;
        sum_diff += std::abs(delta);
        sum_ref += t.f_ref;
        // the sign outside std::polar, whose magnitude may not be negative (libc++ returns NaN for one)
        coef.v.push_back({t.hkl, static_cast<float>(delta) * std::polar(1.0f, static_cast<float>(t.phi_deg * PI / 180.0))});
    }
    out.r_iso = sum_ref > 0 ? sum_diff / sum_ref : 0.0;

    // The map, in units of its RMS, every d_min/3
    coef.ensure_sorted();
    const std::array<int, 3> size = gemmi::get_size_for_hkl(coef, {{0, 0, 0}}, 3.0);
    gemmi::Grid<float> map = MapFromFPhi(gemmi::get_f_phi_on_grid<float>(coef, size, true));
    const double rms = gemmi::calculate_data_statistics(map.data).rms;
    if (rms > 0) {
        for (float &v: map.data)
            v = static_cast<float>(v / rms);
        gemmi::Model m = model.models.at(0);
        out.positive = Peaks(map, m, 1.0);
        for (float &v: map.data)
            v = -v;
        out.negative = Peaks(map, m, -1.0);
    }

    // The coefficients, a negative difference written as its magnitude on the phase turned by 180 degrees
    MtzTable &mtz = out.coefficients;
    mtz.title = "Isomorphous difference map";
    mtz.unit_cell = uc;
    mtz.space_group_name = reference_maps.space_group_name;
    mtz.datasets = {{"HKL_base", "HKL_base", "HKL_base", 0.0f},
                    {"difference_map", "difference_map", "difference_map", wavelength_A}};
    const std::pair<const char *, char> columns[] = {{"H", 'H'}, {"K", 'H'}, {"L", 'H'}, {"F_LIGHT", 'F'},
                                                     {"F_REF", 'F'}, {"DELFWT", 'F'}, {"PHDELWT", 'P'}};
    for (const auto &[label, type]: columns)
        mtz.columns.push_back({label, type, type == 'H' ? 0 : 1, {}});
    for (const Term &t: terms) {
        const double delta = t.f_light - t.f_ref;
        double phi = delta < 0 ? t.phi_deg + 180.0 : t.phi_deg;
        phi -= 360.0 * std::floor(phi / 360.0);
        const float row[] = {static_cast<float>(t.hkl[0]), static_cast<float>(t.hkl[1]), static_cast<float>(t.hkl[2]),
                             static_cast<float>(t.f_light), static_cast<float>(t.f_ref),
                             static_cast<float>(std::abs(delta)), static_cast<float>(phi)};
        for (size_t c = 0; c < mtz.columns.size(); c++)
            mtz.columns[c].values.push_back(row[c]);
    }
    return out;
}
