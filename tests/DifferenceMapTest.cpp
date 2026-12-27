// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <random>
#include <stdexcept>
#include <string>

#include <gemmi/asudata.hpp>
#include <gemmi/fourier.hpp>
#include <gemmi/it92.hpp>
#include <gemmi/sfcalc.hpp>
#include <gemmi/stats.hpp>

#include "../common/Logger.h"
#include "../image_analysis/structure_refinement/DifferenceMap.h"
#include "../image_analysis/structure_refinement/ModelFFT.h"
#include "../image_analysis/structure_refinement/Refinement.h"

namespace {
    // Carbon atoms scattered over the cell, at least 2.5 A apart, each a residue of its own
    gemmi::Structure ScatteredAtoms(const gemmi::UnitCell &cell, const char *group, int n) {
        gemmi::Structure st;
        st.cell = cell;
        st.spacegroup_hm = group;
        st.setup_cell_images();
        gemmi::Model model(1);
        gemmi::Chain chain("A");
        std::mt19937 rng(11);
        std::uniform_real_distribution<double> u(0.0, 1.0);
        std::vector<gemmi::Position> placed;
        while (static_cast<int>(placed.size()) < n) {
            const gemmi::Position p = cell.orthogonalize(gemmi::Fractional(u(rng), u(rng), u(rng)));
            bool clear = true;
            for (const auto &q: placed)
                clear = clear && st.cell.find_nearest_image(q, p, gemmi::Asu::Any).dist() > 2.5;
            if (!clear)
                continue;
            placed.push_back(p);
            gemmi::Residue res;
            res.name = "UNK";
            res.seqid = gemmi::SeqId(static_cast<int>(placed.size()), ' ');
            gemmi::Atom atom;
            atom.name = "C";
            atom.element = gemmi::El::C;
            atom.pos = p;
            atom.occ = 1.0f;
            atom.b_iso = 15.0f;
            res.atoms.push_back(atom);
            chain.residues.push_back(res);
        }
        model.chains.push_back(chain);
        st.models.push_back(model);
        return st;
    }

    // |Fc| and the phase (deg) of the model at every reflection of the asymmetric unit to d_min
    struct Fc {
        std::vector<MergedReflection> merged;
        std::vector<double> phase_deg;
    };

    Fc Calculate(const gemmi::Structure &st, double d_min) {
        const gemmi::SpaceGroup &sg = *st.find_spacegroup();
        const gemmi::ReciprocalAsu asu(&sg);
        const gemmi::GroupOps gops = sg.operations();
        gemmi::StructureFactorCalculator<gemmi::IT92<double>> calc(st.cell);
        const gemmi::Miller lim = st.cell.get_hkl_limits(d_min);
        Fc out;
        for (int h = -lim[0]; h <= lim[0]; h++)
            for (int k = -lim[1]; k <= lim[1]; k++)
                for (int l = -lim[2]; l <= lim[2]; l++) {
                    const gemmi::Miller m{{h, k, l}};
                    if ((h == 0 && k == 0 && l == 0) || !asu.is_in(m) || gops.is_systematically_absent(m)
                        || st.cell.calculate_d(m) < d_min)
                        continue;
                    const std::complex<double> f = calc.calculate_sf_from_model(st.models[0], m);
                    MergedReflection r;
                    r.h = h;
                    r.k = k;
                    r.l = l;
                    r.F = static_cast<float>(std::abs(f));
                    r.sigmaF = 1.0f;
                    r.d = static_cast<float>(st.cell.calculate_d(m));
                    out.merged.push_back(r);
                    out.phase_deg.push_back(std::arg(f) * 180.0 / 3.14159265358979323846);
                }
        return out;
    }

    // The map of exported coefficients: amplitude and phase (deg) columns of a table whose first three are H, K and L,
    // without the rows that have none
    gemmi::Grid<float> MapOfColumns(const MtzTable &mtz, const std::string &f, const std::string &phi,
                                    const gemmi::UnitCell &cell, const gemmi::SpaceGroup *sg) {
        const auto column = [&](const std::string &label) -> const std::vector<float> & {
            for (const auto &c: mtz.columns)
                if (c.label == label)
                    return c.values;
            throw std::runtime_error("no column " + label);
        };
        const auto &h = column("H"), &k = column("K"), &l = column("L"), &amplitude = column(f), &phase = column(phi);
        gemmi::AsuData<std::complex<float>> coef;
        coef.unit_cell_ = cell;
        coef.spacegroup_ = sg;
        for (size_t i = 0; i < h.size(); i++)
            if (std::isfinite(amplitude[i]))
                coef.v.push_back({{{static_cast<int>(h[i]), static_cast<int>(k[i]), static_cast<int>(l[i])}},
                                  std::polar(amplitude[i], static_cast<float>(phase[i] * 3.14159265358979323846 / 180.0))});
        coef.ensure_sorted();
        return MapFromFPhi(gemmi::get_f_phi_on_grid<float>(coef, gemmi::get_size_for_hkl(coef, {{0, 0, 0}}, 3.0), true));
    }
}

TEST_CASE("IsomorphousDifferenceMap_moved_atom", "[DifferenceMap][portable]") {
    const gemmi::UnitCell cell(30, 35, 25, 90, 100, 90);
    gemmi::Structure dark = ScatteredAtoms(cell, "P 1 21 1", 60);
    gemmi::Structure light = dark;
    gemmi::Atom &moved = light.models[0].chains[0].residues[9].atoms[0];
    const gemmi::Position from = moved.pos;
    moved.pos += gemmi::Position(1.2, 0.0, 0.0);
    const gemmi::Position to = moved.pos;

    const Fc fc_dark = Calculate(dark, 1.5);
    Fc fc_light = Calculate(light, 1.5);
    for (auto &r: fc_light.merged)
        r.F *= 3.0f;   // the light merge on another scale, which the map has to take out

    MtzTable maps;
    maps.unit_cell = UnitCell{30, 35, 25, 90, 100, 90};
    maps.space_group_name = "P 1 21 1";
    for (const char *label: {"H", "K", "L", "PHIC"})
        maps.columns.push_back({label, 'R', 1, {}});
    for (size_t i = 0; i < fc_dark.merged.size(); i++) {
        maps.columns[0].values.push_back(static_cast<float>(fc_dark.merged[i].h));
        maps.columns[1].values.push_back(static_cast<float>(fc_dark.merged[i].k));
        maps.columns[2].values.push_back(static_cast<float>(fc_dark.merged[i].l));
        maps.columns[3].values.push_back(static_cast<float>(fc_dark.phase_deg[i]));
    }

    const DifferenceMapResult d = IsomorphousDifferenceMap(fc_light.merged, fc_dark.merged, maps, dark, 1.0f);
    CHECK(d.reflections == fc_dark.merged.size());
    CHECK(d.r_iso > 0.0);
    CHECK(d.r_iso < 0.2);   // one atom of sixty, once the factor of 3 is scaled out
    REQUIRE(!d.positive.empty());
    REQUIRE(!d.negative.empty());
    // The trough where the atom was, the peak where it went, both named by the atom moved
    CHECK(d.negative.front().sigma < -5.0);
    CHECK(d.positive.front().sigma > 5.0);
    CHECK(cell.find_nearest_image(from, d.negative.front().pos, gemmi::Asu::Any).dist() < 0.5);
    CHECK(cell.find_nearest_image(to, d.positive.front().pos, gemmi::Asu::Any).dist() < 0.6);
    CHECK(d.negative.front().nearest_atom == "C UNK A10");
    // DELFWT/PHDELWT for every common reflection
    REQUIRE(d.coefficients.columns.size() == 7);
    CHECK(d.coefficients.columns[5].label == "DELFWT");
    CHECK(d.coefficients.columns[5].values.size() == fc_dark.merged.size());

    // The map of the exported coefficients is the map the peaks were read from. A negative difference is exported as
    // its magnitude on the turned phase, and it has to count in the map too: std::polar of a negative magnitude is
    // NaN in libc++, and MapFromFPhi reads NaN as zero.
    const auto &c = d.coefficients.columns;
    size_t negative = 0;
    for (size_t i = 0; i < c[0].values.size(); i++)
        negative += c[3].values[i] < c[4].values[i];
    CHECK(negative > c[0].values.size() / 4);
    CHECK(negative < c[0].values.size() * 3 / 4);
    const gemmi::Grid<float> map = MapOfColumns(d.coefficients, "DELFWT", "PHDELWT", cell, dark.find_spacegroup());
    const double rms = gemmi::calculate_data_statistics(map.data).rms;
    for (const auto *peaks: {&d.positive, &d.negative})
        for (const DifferencePeak &p: *peaks)
            CHECK(map.interpolate_value(p.pos) / rms == Catch::Approx(p.sigma).margin(0.02));
}

// The same for the maps a refinement reads (blobs, solvent): 2mFo-DFc and mFo-DFc are negative at many reflections, and
// the maps held in memory have to be those of the exported coefficients. A cubic cell has no anisotropic scale, the one
// thing the exported coefficients leave out.
TEST_CASE("RefinementMaps_match_exported_coefficients", "[Refinement][portable]") {
    const gemmi::UnitCell cell(32, 32, 32, 90, 90, 90);
    gemmi::Structure model = ScatteredAtoms(cell, "P 2 3", 25);
    gemmi::Structure truth = model;
    for (int i: {3, 9, 15})
        truth.models[0].chains[0].residues[i].atoms[0].pos += gemmi::Position(0.8, 0.3, 0.0);
    std::vector<MergedReflection> merged = Calculate(truth, 1.8).merged;
    for (size_t i = 0; i < merged.size(); i++) {
        merged[i].sigmaF = 0.03f * merged[i].F + 0.01f;
        merged[i].rfree_flag = i % 10 == 0;
    }

    RefinementSettings settings;
    settings.restrained = false;
    settings.twin = false;
    settings.gpu = false;
    Logger logger("DifferenceMapTest");
    const gemmi::SpaceGroup &sg = *model.find_spacegroup();
    const RefinementResult r = RefineModel(model, merged, cell, sg, 1.0, logger, settings);
    REQUIRE(r.ok);
    REQUIRE(r.maps);
    REQUIRE(r.difference_map);

    const gemmi::Grid<float> diff = MapOfColumns(r.maps->coefficients, "DELFWT", "PHDELWT", cell, &sg);
    REQUIRE(diff.data.size() == r.difference_map->data.size());
    double worst = 0;
    for (size_t i = 0; i < diff.data.size(); i++)
        worst = std::max(worst, std::abs(static_cast<double>(diff.data[i]) - r.difference_map->data[i]));
    CHECK(worst < 0.01 * r.difference_map_rms);
    // The 2mFo-DFc map itself is released once the solvent is read; its rms stays
    const gemmi::Grid<float> map = MapOfColumns(r.maps->coefficients, "FWT_no_fill", "PHWT_no_fill", cell, &sg);
    CHECK(gemmi::calculate_data_statistics(map.data).rms == Catch::Approx(r.map_rms).epsilon(1e-4));
}

// With -A each Bijvoet mate is a row of its own. The map takes each reflection's inverse-variance Friedel mean, so the
// order of the mates in a merge does not matter, and a mate without its partner stands alone.
TEST_CASE("IsomorphousDifferenceMap_Bijvoet_mate_order", "[DifferenceMap]") {
    const gemmi::UnitCell cell(30, 35, 25, 90, 100, 90);
    gemmi::Structure dark = ScatteredAtoms(cell, "P 1 21 1", 60);
    gemmi::Structure light = dark;
    light.models[0].chains[0].residues[9].atoms[0].pos += gemmi::Position(1.2, 0.0, 0.0);
    const Fc fc_dark = Calculate(dark, 1.5);
    const Fc fc_light = Calculate(light, 1.5);

    MtzTable maps;
    maps.unit_cell = UnitCell{30, 35, 25, 90, 100, 90};
    maps.space_group_name = "P 1 21 1";
    for (const char *label: {"H", "K", "L", "PHIC"})
        maps.columns.push_back({label, 'R', 1, {}});
    for (size_t i = 0; i < fc_dark.merged.size(); i++) {
        maps.columns[0].values.push_back(static_cast<float>(fc_dark.merged[i].h));
        maps.columns[1].values.push_back(static_cast<float>(fc_dark.merged[i].k));
        maps.columns[2].values.push_back(static_cast<float>(fc_dark.merged[i].l));
        maps.columns[3].values.push_back(static_cast<float>(fc_dark.phase_deg[i]));
    }

    // Each reflection as two mates, F(+) 10 % above F(-) and measured twice as precisely; every tenth one only as
    // F(+). The mean of the pair by inverse variance is 1.08 F(-).
    const auto anomalous = [](const std::vector<MergedReflection> &merged, bool minus_first) {
        std::vector<MergedReflection> out;
        for (size_t i = 0; i < merged.size(); i++) {
            MergedReflection plus = merged[i], minus = merged[i];
            plus.F *= 1.1f;
            plus.sigmaF = 0.5f;
            minus.h = -minus.h;
            minus.k = -minus.k;
            minus.l = -minus.l;
            if (i % 10 == 0)
                out.push_back(plus);
            else if (minus_first)
                out.insert(out.end(), {minus, plus});
            else
                out.insert(out.end(), {plus, minus});
        }
        return out;
    };
    const std::vector<MergedReflection> ref = anomalous(fc_dark.merged, false);
    const DifferenceMapResult a = IsomorphousDifferenceMap(anomalous(fc_light.merged, false), ref, maps, dark, 1.0f);
    const DifferenceMapResult b = IsomorphousDifferenceMap(anomalous(fc_light.merged, true), ref, maps, dark, 1.0f);
    CHECK(a.reflections == fc_dark.merged.size());
    CHECK(a.reflections == b.reflections);
    CHECK(a.r_iso == b.r_iso);
    CHECK(a.r_iso < 0.2);
    REQUIRE(a.coefficients.columns.size() == b.coefficients.columns.size());
    for (size_t c = 0; c < a.coefficients.columns.size(); c++)
        CHECK(a.coefficients.columns[c].values == b.coefficients.columns[c].values);
}
