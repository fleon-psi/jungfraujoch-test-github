// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include <cmath>
#include <random>

#include "../common/AzimuthalIntegrationMapping.h"
#include "../common/AzimuthalIntegrationProfile.h"
#include "../image_analysis/bragg_integration/BraggIntegrationEngineCPU.h"
#include "../image_analysis/bragg_integration/RingCentre.h"

namespace {

constexpr float BEAM_X = 403.0f, BEAM_Y = 398.0f;   // where the beam is
constexpr float FILE_X = 400.0f, FILE_Y = 400.0f;   // where the file has it
constexpr double ICE_R = 300.0;

DiffractionExperiment Experiment(float beam_x, float beam_y) {
    DiffractionExperiment x(DetJF(2));
    x.DetectorDistance_mm(100.0f).IncidentEnergy_keV(WVL_1A_IN_KEV).BeamX_pxl(beam_x).BeamY_pxl(beam_y);
    x.QSpacingForAzimInt_recipA(0.01f).QRangeForAzimInt_recipA(0.1f, 4.0f);
    return x;
}

double Background(double r, double ice) {
    return 20.0 + ice * std::exp(-0.5 * (r - ICE_R) * (r - ICE_R) / 16.0);
}

// A level background with an ice ring of `ice` counts about the beam, the mean of 100 noisy frames.
std::vector<float> MeanImage(const DiffractionExperiment &x, double ice) {
    std::mt19937 rng(1);
    const size_t width = x.GetXPixelsNum();
    std::vector<float> image(x.GetPixelsNum());
    for (size_t i = 0; i < image.size(); ++i) {
        const double b = Background(std::hypot(i % width - BEAM_X, i / width - BEAM_Y), ice);
        image[i] = static_cast<float>(std::poisson_distribution<int>(100.0 * b)(rng) / 100.0);
    }
    return image;
}

RingCentreComparison Compare(double ice, float measured_x, float measured_y) {
    const auto file = Experiment(FILE_X, FILE_Y), measured = Experiment(measured_x, measured_y);
    return CompareRingCentres(MeanImage(file, ice), AzimuthalIntegrationMapping(file, PixelMask(file)),
                              AzimuthalIntegrationMapping(measured, PixelMask(measured)), 4.0f, 6.0f, 13.0f);
}

}   // namespace

TEST_CASE("RingCentre_IceRingTakesTheCentreItIsRoundAbout", "[Integration][portable]") {
    const auto c = Compare(10.0, BEAM_X, BEAM_Y);
    CHECK(c.apertures > 1000);
    CHECK(c.error_b < c.error_a);
    CHECK(c.PreferB());
}

// A measured centre further out than the file's is refused, however far.
TEST_CASE("RingCentre_RefusesAWorseCentre", "[Integration][portable]") {
    CHECK_FALSE(Compare(10.0, BEAM_X + 8.0f, BEAM_Y - 4.0f).PreferB());
    CHECK_FALSE(Compare(10.0, BEAM_X + 200.0f, BEAM_Y + 50.0f).PreferB());
}

// Nothing in a level background tells two centres apart: the file's stays.
TEST_CASE("RingCentre_LevelBackgroundKeepsTheFileCentre", "[Integration][portable]") {
    CHECK_FALSE(Compare(0.0, BEAM_X, BEAM_Y).PreferB());
}

// What the images are summed over - the plots, the stored profiles - is one set of bins for the run.
TEST_CASE("RingCentre_RingsKeepTheRunsBins", "[Integration][portable]") {
    auto x = Experiment(FILE_X, FILE_Y);
    x.QRangeForAzimInt_recipA(0.1f, std::nullopt);   // up to the detector's corner
    const AzimuthalIntegrationMapping run(x, PixelMask(x));
    x.BeamX_pxl(FILE_X + 8.0f);   // a centre adopted after the run's bins were laid out
    const auto about = RingsAbout(x, run, FILE_X + 15.0f, FILE_Y + 15.0f);
    const AzimuthalIntegrationMapping rings(about, PixelMask(about));
    CHECK(rings.GetBinToQ() == run.GetBinToQ());
    CHECK(rings.GetDiffractionGeometry().GetBeamX_pxl() == FILE_X + 15.0f);
    AzimuthalIntegrationProfile sum(run);
    CHECK_NOTHROW(sum += AzimuthalIntegrationProfile(rings));
}

// An empty aperture on an ice ring that is not round about the centre the crystal is integrated at. With
// the rings drawn about that centre the radial correction looks for the ring's peak beside it and leaves
// most of the ring in the aperture; with the rings about their own, only what the width of the bins blurs.
TEST_CASE("BraggIntegrationEngineCPU_RingsAboutTheirOwnCentre", "[Integration][portable]") {
    auto file = Experiment(FILE_X, FILE_Y);
    const auto measured = Experiment(BEAM_X, BEAM_Y);
    file.ImportBraggIntegrationSettings(
            BraggIntegrationSettings().Integrator(IntegratorMode::BoxSum).BackgroundRadialCorrection(true));
    const size_t width = file.GetXPixelsNum(), npixel = file.GetPixelsNum();

    const auto integrate = [&](const DiffractionExperiment &rings) {
        const AzimuthalIntegrationMapping mapping(rings, PixelMask(rings));
        std::vector<double> sum(mapping.GetBinNumber(), 0.0);
        std::vector<int> count(mapping.GetBinNumber(), 0);
        ImagePreprocessorBuffer image(npixel);
        for (size_t i = 0; i < npixel; ++i) {
            image[i] = static_cast<int32_t>(std::lround(
                    100.0 * Background(std::hypot(i % width - BEAM_X, i / width - BEAM_Y), 10.0)));
            if (const uint16_t bin = mapping.GetPixelToBin()[i]; bin < sum.size()) {
                sum[bin] += image[i];
                ++count[bin];
            }
        }
        std::vector<float> profile(sum.size(), NAN);
        for (size_t i = 0; i < sum.size(); ++i)
            if (count[i] > 0)
                profile[i] = static_cast<float>(sum[i] / count[i]);

        Reflection r{};
        r.h = 1;
        r.predicted_x = BEAM_X + static_cast<float>(ICE_R);
        r.predicted_y = BEAM_Y;
        r.d = file.GetDiffractionGeometry().PxlToRes(r.predicted_x, r.predicted_y);
        r.prescaling_corr = 1.0f;
        r.partiality = 1.0f;
        BraggIntegrationEngineCPU engine(file, PixelMask(file));
        engine.RadialBackgroundFromRings(profile, mapping.Settings().GetQBinCentres_recipA(),
                                         mapping.GetDiffractionGeometry());
        const auto out = engine.Run(image, std::vector<Reflection>{r}, 1, 0);
        REQUIRE(out.size() == 1);
        return std::fabs(out[0].I);
    };
    const float about_file = integrate(file), about_own = integrate(measured);
    INFO("about the file's centre " << about_file << ", about their own " << about_own);
    CHECK(about_own < 0.3f * about_file);
}
