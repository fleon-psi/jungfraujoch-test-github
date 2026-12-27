// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <cmath>
#include <random>
#include <catch2/catch_all.hpp>

#include "../image_analysis/scale_merge/RockingWidthChoice.h"

namespace {
    struct Merge {
        std::vector<MergedReflection> merged;
        std::vector<ScaledFull> fulls;
    };

    // P1 reflections, four fulls each, scattered about the truth by noise_lo (relative) below 10 A and by
    // noise_hi above, with an anomalous difference of anom (relative) measured on each half with anom_noise.
    Merge Make(double noise_lo, double noise_hi, double anom, double anom_noise, unsigned seed) {
        std::mt19937 truth(1), rng(seed);
        std::exponential_distribution<double> wilson(1.0);
        std::uniform_real_distribution<double> u(0.0, 1.0);
        std::normal_distribution<double> g(0.0, 1.0);
        Merge out;
        for (int i = 0; i < 5000; ++i) {
            MergedReflection r;
            r.h = i % 20 + 1; r.k = (i / 20) % 20; r.l = i / 400;
            r.d = static_cast<float>(2.0 + 30.0 * std::pow(u(truth), 3.0));
            const double I = 1000.0 * wilson(truth);
            const double dI = anom * I * g(truth);
            const double noise = r.d > 10.0f ? noise_lo : noise_hi;
            double sum = 0.0;
            for (int j = 0; j < 4; ++j) {
                ScaledFull f;
                f.h = r.h; f.k = r.k; f.l = r.l; f.d = r.d;
                f.I = static_cast<float>(I * (1.0 + noise * g(rng)));
                sum += f.I;
                out.fulls.push_back(f);
            }
            r.I = static_cast<float>(sum / 4.0);
            for (int h = 0; h < 2; ++h)
                r.anom_half[h] = static_cast<float>(dI + anom_noise * I * g(rng));
            out.merged.push_back(r);
        }
        return out;
    }

    MergeAgreementComparison Compare(const Merge &a, const Merge &b) {
        return CompareMergeAgreement(a.merged, a.fulls, b.merged, b.fulls, gemmi::get_spacegroup_p1(), 2);
    }
}

TEST_CASE("CompareMergeAgreement_LowResolutionAgreementDecides", "[RockingWidth]") {
    // b agrees better at low resolution and the same elsewhere, with no anomalous signal in either.
    const auto a = Make(0.10, 0.10, 0.0, 0.05, 2);
    const auto b = Make(0.05, 0.10, 0.0, 0.05, 2);
    const auto c = Compare(a, b);
    CHECK(c.r_meas_low.value[1] < c.r_meas_low.value[0]);
    CHECK(c.prefer_b);
    CHECK_FALSE(Compare(b, a).prefer_b);
}

TEST_CASE("CompareMergeAgreement_AnomalousSignalFirst", "[RockingWidth]") {
    // b agrees better at low resolution but loses the anomalous signal: the anomalous signal decides.
    const auto a = Make(0.10, 0.10, 0.05, 0.02, 3);
    const auto b = Make(0.05, 0.10, 0.05, 0.08, 3);
    const auto c = Compare(a, b);
    CHECK(c.anom_cc.value[1] < c.anom_cc.value[0]);
    CHECK(c.r_meas_low.value[1] < c.r_meas_low.value[0]);
    CHECK_FALSE(c.prefer_b);
}

TEST_CASE("CompareMergeAgreement_NoSignalNoAnomalousVerdict", "[RockingWidth]") {
    // Without an anomalous signal CCanom is noise in both and does not decide: low resolution does.
    const auto a = Make(0.10, 0.10, 0.0, 0.05, 6);
    const auto b = Make(0.05, 0.10, 0.0, 0.05, 7);
    const auto c = Compare(a, b);
    CHECK(c.prefer_b);
    CHECK(c.reason.find("better on low-resolution R_meas") == 0);
}

TEST_CASE("CompareMergeAgreement_BetterHereWorseThereKeepsA", "[RockingWidth]") {
    // b agrees better at low resolution and worse everywhere else: a stays.
    const auto a = Make(0.10, 0.05, 0.0, 0.05, 8);
    const auto b = Make(0.05, 0.10, 0.0, 0.05, 8);
    const auto c = Compare(a, b);
    CHECK(c.r_meas_low.value[1] < c.r_meas_low.value[0]);
    CHECK(c.r_meas.value[1] > c.r_meas.value[0]);
    CHECK_FALSE(c.prefer_b);
}

TEST_CASE("CompareMergeAgreement_HigherLowResolutionIsNotBetter", "[RockingWidth]") {
    // b is a with its low-resolution fulls read higher, by a factor growing with d, and their relative spread
    // unchanged: b agrees no better, though its best-measured reflections now weigh more in a plain R_meas.
    const auto a = Make(0.05, 0.10, 0.0, 0.05, 2);
    auto b = a;
    for (auto &f : b.fulls)
        if (f.d > 10.0f) f.I *= f.d / 10.0f;
    for (auto &r : b.merged)
        if (r.d > 10.0f) r.I *= r.d / 10.0f;
    const auto c = Compare(a, b);
    CHECK(c.r_meas.value[1] == Catch::Approx(c.r_meas.value[0]).epsilon(1e-6));
    CHECK(c.r_meas_low.value[1] == Catch::Approx(c.r_meas_low.value[0]).epsilon(1e-6));
    CHECK_FALSE(c.prefer_b);
}

TEST_CASE("CompareMergeAgreement_SameMergeKeepsA", "[RockingWidth]") {
    // Two merges that differ by nothing but their noise: neither stands clear, a stays.
    const auto a = Make(0.10, 0.10, 0.05, 0.05, 4);
    const auto b = Make(0.10, 0.10, 0.05, 0.05, 5);
    CHECK_FALSE(Compare(a, b).prefer_b);
}

TEST_CASE("CompareMergeAgreement_TermsStandForTheFulls", "[RockingWidth]") {
    // A merge reduced to what the comparison reads compares as the merge itself does, and reflections only one
    // of the two merges holds count for neither.
    const auto a = Make(0.10, 0.10, 0.05, 0.02, 4);
    auto b = Make(0.05, 0.10, 0.05, 0.03, 5);
    const auto c = Compare(a, b);
    const auto terms_a = MergeAgreementTermsOf(a.merged, a.fulls, gemmi::get_spacegroup_p1(), 2);
    for (int i = 0; i < 100; ++i) {
        MergedReflection r;
        r.h = 50 + i; r.k = 1; r.l = 1; r.d = 5.0f; r.I = 100.0f;
        b.merged.push_back(r);
        for (int j = 0; j < 3; ++j) {
            ScaledFull f;
            f.h = r.h; f.k = r.k; f.l = r.l; f.d = r.d; f.I = 100.0f + static_cast<float>(10 * j);
            b.fulls.push_back(f);
        }
    }
    const auto t = CompareMergeAgreement(terms_a, MergeAgreementTermsOf(b.merged, b.fulls, gemmi::get_spacegroup_p1(), 2), 2);
    for (const auto &[x, y] : {std::make_pair(&c.anom_cc, &t.anom_cc), std::make_pair(&c.r_meas_low, &t.r_meas_low),
                               std::make_pair(&c.r_meas, &t.r_meas)}) {
        CHECK(x->n == y->n);
        for (int m = 0; m < 2; ++m) {
            CHECK(x->value[m] == y->value[m]);
            CHECK(x->se[m] == y->se[m]);
        }
        CHECK(x->se_diff == y->se_diff);
    }
    CHECK(c.prefer_b == t.prefer_b);
    CHECK(c.reason == t.reason);
}

// Two merges that differ in a stretch of observations: one holds, besides four good observations of each reflection,
// two from a stretch whose intensities are off by a factor of its own per reflection; the other is made without
// them. Judged on the good observations alone, each predicted by the others, the merge without the stretch agrees
// better - and where the stretch's observations are as good as the rest, the merge with them is no worse.
TEST_CASE("HeldOutAgreementTerms_StretchJudgedOnTheObservationsOutsideIt", "[RockingWidth]") {
    auto make = [](double stretch_error, bool with_stretch) {
        std::mt19937 truth(1), rng(2);
        std::exponential_distribution<double> wilson(1.0);
        std::normal_distribution<double> g(0.0, 1.0);
        std::vector<HeldOutObservation> obs;
        for (int32_t key = 0; key < 3000; ++key) {
            const double I = 1000.0 * wilson(truth);
            const double off = std::exp(stretch_error * g(truth));
            for (int32_t j = 0; j < 6; ++j) {
                const bool in_stretch = j >= 4;
                const double I_obs = I * (in_stretch ? off : 1.0) * (1.0 + 0.05 * g(rng));
                if (in_stretch && !with_stretch) continue;
                obs.push_back({static_cast<uint64_t>(key), static_cast<float>(I_obs),
                               static_cast<float>(0.05 * I + 10.0), 5.0f, !in_stretch, false, j, key, 0, 0});
            }
        }
        return obs;
    };
    const auto compare = [&](double stretch_error) {
        const auto [with, without] = HeldOutAgreementTerms(make(stretch_error, true), make(stretch_error, false));
        return CompareMergeAgreement(with, without, 2).r_meas;
    };
    const auto bad = compare(0.5);
    CHECK(bad.n == 3000);
    CHECK(bad.value[1] < bad.value[0] - 2.0 * bad.se_diff);
    const auto good = compare(0.0);
    CHECK(good.value[1] >= good.value[0]);
}

// The merge that rejects more of the observations outside the stretch is not judged on fewer of them: an outlier
// one merge rejects is left out of both. Two merges of the same observations, one of which rejects the worst tenth
// outside the stretch as outliers, read the same.
TEST_CASE("HeldOutAgreementTerms_SameObservationsInBoth", "[RockingWidth]") {
    std::mt19937 rng(3);
    std::exponential_distribution<double> wilson(1.0);
    std::normal_distribution<double> g(0.0, 1.0);
    std::uniform_real_distribution<double> u(0.0, 1.0);
    std::vector<HeldOutObservation> a, b;
    for (int32_t key = 0; key < 3000; ++key) {
        const double I = 1000.0 * wilson(rng);
        for (int32_t j = 0; j < 5; ++j) {
            const bool outlier = u(rng) < 0.1;
            const double I_obs = I * (1.0 + (outlier ? 0.5 : 0.05) * g(rng));
            const HeldOutObservation o{static_cast<uint64_t>(key), static_cast<float>(I_obs),
                                       static_cast<float>(0.05 * I + 10.0), 5.0f, true, false, j, key, 0, 0};
            a.push_back(o);
            b.push_back(o);
            b.back().rejected = outlier;
        }
    }
    const auto [ta, tb] = HeldOutAgreementTerms(a, b);
    const auto m = CompareMergeAgreement(ta, tb, 2).r_meas;
    CHECK(m.value[0] == Catch::Approx(m.value[1]));
}

// A stretch whose observations are off by a factor of their own per reflection disagrees with the rest beyond how much
// the rest disagrees with itself; a stretch measured as well as the rest does not.
TEST_CASE("StretchAgreementTerms_StretchAgainstTheRest", "[RockingWidth]") {
    auto compare = [](double stretch_error) {
        std::mt19937 truth(4), rng(5);
        std::exponential_distribution<double> wilson(1.0);
        std::normal_distribution<double> g(0.0, 1.0);
        std::vector<HeldOutObservation> obs;
        for (int32_t key = 0; key < 3000; ++key) {
            const double I = 1000.0 * wilson(truth);
            const double off = std::exp(stretch_error * g(truth));
            for (int32_t j = 0; j < 6; ++j) {
                const bool in_stretch = j >= 4;
                const double I_obs = I * (in_stretch ? off : 1.0) * (1.0 + 0.05 * g(rng));
                obs.push_back({static_cast<uint64_t>(key), static_cast<float>(I_obs),
                               static_cast<float>(0.05 * I + 10.0), 5.0f, !in_stretch, false, j, key, 0, 0});
            }
        }
        const auto [rest, stretch] = StretchAgreementTerms(obs);
        return CompareMergeAgreement(rest, stretch, 2).r_meas;
    };
    const auto bad = compare(0.5);
    CHECK(bad.n == 3000);
    CHECK(bad.value[1] > bad.value[0] + 2.0 * bad.se_diff);
    const auto good = compare(0.0);
    CHECK(good.value[1] <= good.value[0] + 2.0 * good.se_diff);
}
