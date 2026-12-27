/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import { ReactNode } from "react";
import { Box, Typography } from "@mui/material";

/** A calm placeholder for "no data yet" areas (empty plots, previews, tables):
 *  a muted icon over a short line of helper text, centred in its container. */
function EmptyState({ icon, text }: { icon: ReactNode; text: string }) {
    return (
        <Box sx={{ display: "flex", flexDirection: "column", alignItems: "center",
                   justifyContent: "center", gap: 1, width: "100%", minHeight: 160, py: 4,
                   color: "text.disabled" }}>
            <Box sx={{ fontSize: 44, display: "flex" }}>{icon}</Box>
            <Typography variant="body2" color="text.secondary">{text}</Typography>
        </Box>
    );
}

export default EmptyState;
