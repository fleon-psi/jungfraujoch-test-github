// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "SpotTilesTestData.h"

TEST_CASE("SpotTiles_MatchWholeFrame", "[SpotWidth]") {
    auto frames = ReadFrames();
    REQUIRE(!frames.empty());
    const auto host = [](Frame &f) -> ImagePreprocessorBuffer & { return f.image; };

    // As the pre-scan reads them.
    CheckFrames(frames, host, SPOT_TILE_HALF, FOOTPRINT_TILE_HALF);
    // Squares too small for the footprint: its spots are measured again on the larger squares...
    CHECK(CheckFrames(frames, host, spot_width::R_BKG_OUT, spot_width::R_BKG_OUT + 1).larger > 0);
    // ... and on the frame, where the larger squares would be more than it.
    CHECK(CheckFrames(frames, host, spot_width::R_BKG_OUT, 4000).whole_frame > 0);
    // Squares so large that the frame is read instead from the start.
    CHECK(CheckFrames(frames, host, 1000, FOOTPRINT_TILE_HALF).whole_frame == 0);
}
