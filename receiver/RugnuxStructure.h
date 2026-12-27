// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <memory>
#include <mutex>
#include <optional>
#include <string>

#include "gemmi/model.hpp"
#include "gemmi/symmetry.hpp"

#include "../common/JFJochMessages.h"
#include "../common/Logger.h"
#include "../common/MtzTable.h"
#include "../common/UnitCell.h"
#include "../image_analysis/structure_refinement/ModelValidation.h"
#include "RugnuxLiveStatus.h"

struct PlacedModelOutput;

enum class RugnuxMapType { TwoFoFc, FoFc, Anomalous };

// The placed model and map coefficients of a live run for a viewer: the maps made in memory when first asked for
class RugnuxStructure {
    std::shared_ptr<const gemmi::Structure> model;
    UnitCell cell;
    gemmi::SpaceGroup space_group;
    std::optional<MtzTable> coefficients;   // FWT/PHWT and DELFWT/PHDELWT, as <prefix>_maps.mtz holds them

    mutable std::mutex structure_mutex;
    mutable std::optional<std::string> model_cif;
    mutable std::optional<std::string> map_2fofc, map_fofc, map_anom;
public:
    // How far the maps reach beyond the model where it is wider than the cell.
    static constexpr double MAP_MARGIN_A = 5.0;

    RugnuxStructure(std::shared_ptr<const gemmi::Structure> model, const UnitCell &cell,
                    const gemmi::SpaceGroup &space_group, std::optional<MtzTable> coefficients);
    bool HasMaps() const;
    // The coefficients include the anomalous difference map (ANOM/PHANOM): the merge kept the Bijvoet pairs.
    bool HasAnomalousMap() const;
    std::string ModelCif() const;
    // A CCP4 map sampled every d_min/3, on one unit cell centred on the model.
    // Along an axis where the model reaches further than the cell, the map covers the model plus MAP_MARGIN_A instead.
    // The mean and RMS in the header are those of the cell. Empty where there are no coefficients.
    std::string Map(RugnuxMapType type) const;
};

// The model step's structures, to the live status for the broker's viewer routes
void PublishStructures(RugnuxLiveStatus &status, const PlacedModelOutput &placed, const ModelMaps *maps,
                       const PlacedModelOutput *refined, const ModelMaps *refined_maps);

// An END that does not fit MESSAGE_SIZE_FOR_START_END fails the collection: it goes without them, with a warning -
// without the structure blocks (maps, models, blobs) where that is enough, else without the merged data as well
void DropResultBlocks(EndMessage &message);
void DropResultBlocksThatDoNotFit(EndMessage &message, RugnuxLiveStatus *status, Logger &logger);
