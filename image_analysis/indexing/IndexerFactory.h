// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <memory>
#include "Indexer.h"

std::unique_ptr<Indexer> CreateIndexer(const DiffractionExperiment& experiment);


