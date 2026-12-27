/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import { memo, useState } from "react";
import { ToggleButton, ToggleButtonGroup } from "@mui/material";
import SettingsPanel from "./SettingsPanel";
import TiffImageViewer from "./TiffImageViewer";

/** Full-width panel that fetches and renders the detector pixel mask (bit-wise
 *  colours) from the broker. Full mask = every reason; user mask = the uploaded
 *  mask only. Manual: press Load/Reload to fetch. */
function MaskVisualization() {
    const [src, setSrc] = useState<"full" | "user">("full");
    return (
        <SettingsPanel title="Mask visualization">
            <ToggleButtonGroup color="primary" exclusive size="small" value={src}
                               onChange={(_e, v) => { if (v) setSrc(v); }}>
                <ToggleButton value="full">Full mask</ToggleButton>
                <ToggleButton value="user">User mask</ToggleButton>
            </ToggleButtonGroup>
            <TiffImageViewer
                url={src === "full" ? "/config/mask.tiff" : "/config/user_mask.tiff"}
                variant="mask"/>
        </SettingsPanel>
    );
}

export default memo(MaskVisualization);
