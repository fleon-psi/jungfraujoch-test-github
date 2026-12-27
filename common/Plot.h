// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <vector>
#include <cstdint>
#include <string>
#include <optional>

enum class PlotType {
    BkgEstimate, SpindleBlindFraction, AzInt, AzInt1D, SpotCount, SpotCountLowRes, SpotCountIndexed, SpotCountIceRing,
    IndexingRate, IndexingUnitCellLength,
    IndexingUnitCellAngle, ErrorPixels, SaturatedPixels, ImageCollectionEfficiency, ReceiverDelay, ReceiverFreeSendBuf,
    ROISum, ROIMean, ROIMaxCount, ROIPixels, ROIWeightedX, ROIWeightedY, PacketsReceived, MaxValue,
    ResolutionEstimate,  ProfileRadius, Mosaicity, BFactor, PixelSum, StrongPixels,
    RefinementBeamX, RefinementBeamY, ImageProcessingTime, IntegratedReflections,
    ImageScaleFactor, ImageScaleCC, CompressionRatio, IndexingLatticeCount, IceRingScore, ImageMerged
};

enum class PlotAzintUnit {
    Q_recipA, TwoTheta_deg, d_A
};

struct PlotRequest {
    PlotType type = PlotType::BkgEstimate;
    uint64_t binning = 0;
    bool experimental_coord = false;
    PlotAzintUnit azint_unit = PlotAzintUnit::Q_recipA;
    std::optional<float> fill_value;
};
