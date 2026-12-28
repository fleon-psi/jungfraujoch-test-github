// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include <algorithm>
#include <cstring>
#include <map>
#include <random>

#include "../common/JFJochMath.h"
#include "../image_analysis/bragg_prediction/BraggPredictionGPU.h"
#include "../image_analysis/bragg_prediction/BraggPredictionRot.h"
#include "../image_analysis/bragg_prediction/BraggPredictionRotGPU.h"
#include "BraggPredictionTestData.h"
#include "GpuParity.h"

namespace {
    // Both engines take the same float operations on every reflection, but the card fuses a multiplication and an addition
    // where the host build does not, and has its own sin, cos, exp, erf and atan2, one or two ulp from the host's.
    // Two ulp of a pixel coordinate up to 4096:
    constexpr double POSITION = 5e-4;
    // of a reciprocal length up to 1 / A:
    constexpr double EWALD = 1.2e-7;
    // Four ulp (two of the card's atan2, one of the host's, one of the conversion to degrees) of an angle up to 64 deg:
    constexpr double PHI = 1.6e-5;
    // Two ulp; a rotation's Lorentz factor and partiality go with 1 / zeta, whose own ulp counts up to 1 / min_zeta, 20
    // times, more.
    constexpr double RELATIVE_STILL = 2.4e-7, RELATIVE_ROTATION = 5e-6;

    // By hkl and the rank within it, as one hkl can have both its rocking solutions on a frame (in order of delta_phi).
    using PredictionKey = std::tuple<int, int, int, bool>;

    std::map<PredictionKey, Reflection> Predict(BraggPrediction &engine, const DiffractionExperiment &experiment,
                                                const CrystalLattice &lattice, const BraggPredictionSettings &settings) {
        const int n = engine.Calc(experiment, lattice, settings);
        std::map<PredictionKey, Reflection> out;
        for (int i = 0; i < n; i++) {
            const Reflection &r = engine.GetReflections()[i];
            out[{r.h, r.k, r.l, out.contains({r.h, r.k, r.l, false})}] = r;
        }
        REQUIRE(out.size() == static_cast<size_t>(n));
        return out;
    }

    // Both predictors on one lattice, every quantity both produce compared as a field of its own, so that no factor can
    // hide behind another in a product.
    std::map<PredictionKey, Reflection> Compare(const std::string &name, BraggPrediction &cpu, BraggPrediction &gpu,
                                                const DiffractionExperiment &experiment, const CrystalLattice &lattice,
                                                const BraggPredictionSettings &settings) {
        const auto a = Predict(cpu, experiment, lattice, settings), b = Predict(gpu, experiment, lattice, settings);
        REQUIRE(a.size() > 50);
        size_t matched = 0;
        const bool rotation = name == "Bragg prediction, rotation";
        double position = 0, relative = 0, ewald = 0, phi = 0;
        const auto of = [&](float x, float y) { relative = Larger(relative, std::fabs(y - x) / std::fabs(x)); };
        for (const auto &[key, x] : a) {
            const auto it = b.find(key);
            if (it == b.end())
                continue;
            const Reflection &y = it->second;
            matched++;
            position = Larger(position, std::hypot(y.predicted_x - x.predicted_x, y.predicted_y - x.predicted_y));
            ewald = Larger(ewald, std::fabs(y.dist_ewald - x.dist_ewald));
            if (!std::isnan(x.delta_phi_deg) || !std::isnan(y.delta_phi_deg))   // none for a reflection behind the sample
                phi = Larger(phi, std::fabs(y.delta_phi_deg - x.delta_phi_deg));
            of(x.d, y.d);
            of(x.prescaling_corr, y.prescaling_corr);
            of(x.qe_corr, y.qe_corr);
            of(x.flight_corr, y.flight_corr);
            of(1 + x.partiality, 1 + y.partiality);
        }
        CHECK_PARITY(name, "reflections only one engine predicts, share",
                     static_cast<double>(a.size() + b.size() - 2 * matched) / a.size(), 0);
        CHECK_PARITY(name, "predicted position, pixels", position, POSITION);
        CHECK_PARITY(name, "d, corrections and 1 + partiality, relative", relative,
                     rotation ? RELATIVE_ROTATION : RELATIVE_STILL);
        CHECK_PARITY(name, "distance from the Ewald sphere, 1/A", ewald, EWALD);
        CHECK_PARITY(name, "delta phi, deg", phi, PHI);
        return a;
    }
}

TEST_CASE("BraggPredictionGPU_AsCPU", "[gpu][BraggPrediction]") {
    DiffractionExperiment experiment(DetJF4M());
    experiment.DetectorDistance_mm(100.0).BeamX_pxl(1500.0).BeamY_pxl(1000.0).IncidentEnergy_keV(12.0);
    const CrystalLattice lattice(Coord{30, 10, 0}, Coord{-15, 45, 0}, Coord{0, 0, 150});
    BraggPredictionSettings settings{.high_res_A = 2.0, .ewald_dist_cutoff = 0.0015, .max_h = 30, .max_k = 30, .max_l = 75};
    BraggPrediction cpu;
    BraggPredictionGPU gpu;

    SECTION("a detector tilted about both axes") {
        experiment.PoniRot1_rad(0.04).PoniRot2_rad(-0.025);
        float qe = 1, flight = 1;
        for (const auto &[key, r] : Compare("Bragg prediction, still", cpu, gpu, experiment, lattice, settings)) {
            qe = std::min(qe, r.qe_corr);
            flight = std::max(flight, r.flight_corr);
        }
        // The sensor correction is several per cent here and the air's a few tenths of one: at 1 they would agree
        // because both engines had dropped them.
        CHECK(qe < 0.99f);
        CHECK(flight > 1.0f);
    }
    SECTION("every centring") {
        for (const char centring : {'A', 'B', 'C', 'I', 'F', 'R'}) {
            CAPTURE(centring);
            settings.centering = centring;
            Compare("Bragg prediction, still", cpu, gpu, experiment, lattice, settings);
        }
    }
    SECTION("a wavelength that puts reflections behind the sample") {
        experiment.IncidentEnergy_keV(3.0 / WVL_1A_IN_KEV);
        settings.high_res_A = 3.0;
        settings.ewald_dist_cutoff = 0.1;
        Compare("Bragg prediction, still", cpu, gpu, experiment, lattice, settings);
    }
    SECTION("a window that widens with resolution") {
        settings.high_res_A = 1.8;
        settings.max_l = 90;
        settings.window_c0 = 1e-4f;
        settings.window_ang = 0.06f * static_cast<float>(PI) / 180.0f;
        settings.window_bw = 0.006f;
        Compare("Bragg prediction, still", cpu, gpu, experiment, lattice, settings);
    }
    SECTION("more reflections than the buffer starts with") {
        CHECK(Compare("Bragg prediction, still", cpu, gpu, LargeCellExperiment(), LargeCell(), LargeCellSettings()).size()
              > BraggPrediction::kPredictionCapacity);
    }
}

TEST_CASE("BraggPredictionRotGPU_AsCPU", "[gpu][BraggPrediction]") {
    DiffractionExperiment experiment(DetJF4M());
    experiment.DetectorDistance_mm(100.0).BeamX_pxl(1500.0).BeamY_pxl(1000.0).IncidentEnergy_keV(12.0)
            .Goniometer(GoniometerAxis("omega", 0.0f, 0.1f, Coord(-1, 0, 0), {}));
    const CrystalLattice lattice(Coord{30, 10, 0}, Coord{-15, 45, 0}, Coord{0, 0, 150});
    BraggPredictionSettings settings{.high_res_A = 2.0, .max_h = 30, .max_k = 30, .max_l = 75};
    BraggPredictionRot cpu;
    BraggPredictionRotGPU gpu;

    SECTION("a detector tilted about both axes") {
        experiment.PoniRot1_rad(0.04).PoniRot2_rad(-0.025);
        float qe = 1, flight = 1;
        for (const auto &[key, r] : Compare("Bragg prediction, rotation", cpu, gpu, experiment, lattice, settings)) {
            qe = std::min(qe, r.qe_corr);
            flight = std::max(flight, r.flight_corr);
        }
        CHECK(qe < 0.99f);
        CHECK(flight > 1.0f);
    }
    SECTION("a wedge with both rocking solutions of many reflections on the frame, in the same order") {
        experiment.BeamX_pxl(1100.0).Goniometer(GoniometerAxis("omega", 0.0f, 60.0f, Coord(-1, 0, 0), {}));
        settings.high_res_A = 2.5;
        settings.wedge_deg = 60.0f;
        const auto a = Compare("Bragg prediction, rotation", cpu, gpu, experiment, lattice, settings);
        CHECK(std::count_if(a.begin(), a.end(), [](const auto &r) { return std::get<3>(r.first); }) > 10);
        for (BraggPrediction *engine : {static_cast<BraggPrediction *>(&cpu), static_cast<BraggPrediction *>(&gpu)}) {
            const int n = engine->Calc(experiment, lattice, settings);
            const auto &r = engine->GetReflections();
            CHECK(std::is_sorted(r.begin(), r.begin() + n, [](const Reflection &p, const Reflection &q) {
                return std::make_tuple(p.h, p.k, p.l, p.delta_phi_deg) < std::make_tuple(q.h, q.k, q.l, q.delta_phi_deg);
            }));
        }
    }
    SECTION("more reflections than the buffer starts with") {
        CHECK(Compare("Bragg prediction, rotation", cpu, gpu, LargeCellExperiment(), LargeCell(), LargeCellSettings()).size()
              > BraggPrediction::kPredictionCapacity);
    }
}

namespace {
    class BraggPredictionRotGPUFullBox : public BraggPredictionRotGPU {
    public:
        BraggPredictionRotGPUFullBox() { enumerate_full_box = true; }
    };
}

TEST_CASE("BraggPredictionRotGPU_ColumnRangeKeepsEveryReflection", "[gpu][BraggPrediction]") {
    // The GPU counterpart of BraggPredictionRot_ColumnRangeKeepsEveryReflection: the kernel walking only
    // the l of each column that can pass predicts bit for bit what it does walking the whole box.
    std::mt19937 rng(20261017);
    std::uniform_real_distribution<float> u(0.0f, 1.0f);
    auto unit = [&] {
        while (true) {
            const Coord v(2 * u(rng) - 1, 2 * u(rng) - 1, 2 * u(rng) - 1);
            if (v.Length() > 0.1f && v.Length() < 1.0f) return v.Normalize();
        }
    };
    const char centerings[] = {'P', 'I', 'C', 'F', 'R', 'A'};
    BraggPredictionRotGPU pred;
    BraggPredictionRotGPUFullBox full;
    pred.output_limit = full.output_limit = 1000000;
    int cases = 0, predicted = 0;
    while (cases < 300) {
        const Coord a = unit() * (5.0f + 195.0f * u(rng));
        const Coord b = unit() * (5.0f + 195.0f * u(rng));
        const Coord c = unit() * (5.0f + 195.0f * u(rng));
        if (std::fabs(a * (b % c)) < 0.3f * a.Length() * b.Length() * c.Length())
            continue;   // too flat a cell
        const CrystalLattice lattice(a, b, c);

        DiffractionExperiment experiment(DetJF4M());
        experiment.DetectorDistance_mm(50.0f + 350.0f * u(rng))
                .BeamX_pxl(2068.0f * u(rng)).BeamY_pxl(2164.0f * u(rng))
                .PoniRot1_rad(0.3f * (u(rng) - 0.5f)).PoniRot2_rad(0.3f * (u(rng) - 0.5f))
                .IncidentEnergy_keV(6.0f + 19.0f * u(rng));
        const float wedge_deg = 0.01f + 2.0f * u(rng);
        experiment.Goniometer(GoniometerAxis("omega", 360.0f * u(rng), wedge_deg, unit(), {}));

        const float longest = std::max({a.Length(), b.Length(), c.Length()});
        BraggPredictionSettings settings{
            .high_res_A = std::max(0.7f + 3.0f * u(rng), longest / 100.0f),
            .max_h = 0, .max_k = 0, .max_l = 0,
            .centering = centerings[rng() % 6],
            .wedge_deg = wedge_deg,
            .mosaicity_deg = 0.01f + u(rng),
            .min_zeta = u(rng) < 0.2f ? 0.0f : 0.01f + 0.2f * u(rng),
            .mosaicity_multiplier = 2.0f + 4.0f * u(rng),
            .bandwidth_sigma = u(rng) < 0.5f ? 0.0f : 0.01f * u(rng)
        };
        settings.max_h = static_cast<int>(std::ceil(a.Length() / settings.high_res_A));
        settings.max_k = static_cast<int>(std::ceil(b.Length() / settings.high_res_A));
        settings.max_l = static_cast<int>(std::ceil(c.Length() / settings.high_res_A));

        const int n = pred.Calc(experiment, lattice, settings);
        const int n_full = full.Calc(experiment, lattice, settings);
        INFO("case " << cases);
        REQUIRE(n == n_full);
        for (int i = 0; i < n; i++) {
            const auto &x = pred.GetReflections()[i];
            const auto &y = full.GetReflections()[i];
            REQUIRE(x.h == y.h);
            REQUIRE(x.k == y.k);
            REQUIRE(x.l == y.l);
            REQUIRE(x.delta_phi_deg == y.delta_phi_deg);
            REQUIRE(x.predicted_x == y.predicted_x);
            REQUIRE(x.predicted_y == y.predicted_y);
            REQUIRE(x.d == y.d);
            REQUIRE(x.dist_ewald == y.dist_ewald);
            REQUIRE(x.prescaling_corr == y.prescaling_corr);
            REQUIRE(x.qe_corr == y.qe_corr);
            REQUIRE(x.flight_corr == y.flight_corr);
            REQUIRE(x.partiality == y.partiality);
            REQUIRE(x.zeta == y.zeta);
            REQUIRE(x.image_scale_corr == y.image_scale_corr);
        }
        predicted += n;
        cases++;
    }
    CHECK(predicted > 0);
}

TEST_CASE("BraggPredictionRotGPU_DeviceOrderMatchesHost", "[gpu][BraggPrediction]") {
    // The GPU predictor orders and selects its reflections on the device. What it returns has to be what
    // OrderOutput and TruncateToOutput make of the same predictions on the host: the full list in hkl,
    // delta_phi order, and under a cap the best-recorded ones in TruncateToOutput's order.
    const auto experiment = LargeCellExperiment();
    const auto lattice = LargeCell();
    const auto settings = LargeCellSettings();

    BraggPredictionRotGPU gpu;
    gpu.output_limit = 1 << 30;
    const int n = gpu.Calc(experiment, lattice, settings);
    REQUIRE(n > BraggPrediction::kPredictionCapacity);
    const std::vector<Reflection> all(gpu.GetReflections().begin(), gpu.GetReflections().begin() + n);
    CHECK(std::is_sorted(all.begin(), all.end(), [](const Reflection &a, const Reflection &b) {
        if (a.h != b.h) return a.h < b.h;
        if (a.k != b.k) return a.k < b.k;
        if (a.l != b.l) return a.l < b.l;
        return a.delta_phi_deg < b.delta_phi_deg;
    }));

    for (const int limit : {n - 1, n / 2, n / 7, 1}) {
        std::vector<Reflection> host = all;
        std::partial_sort(host.begin(), host.begin() + limit, host.end(),
                          [](const Reflection &a, const Reflection &b) {
                              if (a.partiality != b.partiality) return a.partiality > b.partiality;
                              if (a.dist_ewald != b.dist_ewald) return a.dist_ewald < b.dist_ewald;
                              if (a.h != b.h) return a.h < b.h;
                              if (a.k != b.k) return a.k < b.k;
                              return a.l < b.l;
                          });
        gpu.output_limit = limit;
        REQUIRE(gpu.Calc(experiment, lattice, settings) == limit);
        INFO("limit " << limit);
        // Field by field: the kernel leaves the intensity fields unset, so the bytes of two runs differ there.
        auto same = [](const Reflection &a, const Reflection &b) {
            return a.h == b.h && a.k == b.k && a.l == b.l && a.delta_phi_deg == b.delta_phi_deg
                   && a.predicted_x == b.predicted_x && a.predicted_y == b.predicted_y && a.d == b.d
                   && a.dist_ewald == b.dist_ewald && a.partiality == b.partiality && a.zeta == b.zeta
                   && a.image_scale_corr == b.image_scale_corr;
        };
        size_t ndiff = 0;
        for (int i = 0; i < limit; i++)
            ndiff += !same(host[i], gpu.GetReflections()[i]);
        CHECK(ndiff == 0);
    }
}
