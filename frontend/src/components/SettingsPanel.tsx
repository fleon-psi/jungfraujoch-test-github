/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import { ReactNode } from "react";
import { Alert, Box, Button, Divider, Paper, Snackbar, Stack, Tooltip, Typography } from "@mui/material";
import { indigo } from "@mui/material/colors";
import { SxProps, Theme } from "@mui/material/styles";
import { SystemStyleObject } from "@mui/system";
import { TypographyProps } from "@mui/material/Typography";
import { UploadSnackbar } from "./useUpload";
import { drawerColours } from "../theme";

/** The panel title row: a light-blue (sidebar) band with a lime left accent, echoing
 *  the selected sidebar entry so the cards feel part of the same system; at night the
 *  selected entry's indigo tint, which the light text reads on. Exported so
 *  DetectorSettings (which doesn't use SettingsPanel) can match. */
export const panelHeaderSx = {
    px: 3, py: 1.75, borderLeft: "4px solid", borderColor: "secondary.main",
    bgcolor: (t: Theme) => t.palette.mode === "dark" ? drawerColours("dark").selected : indigo[50],
};

/** Uniform look for the inline <b> section labels used inside the config panels:
 *  small uppercase captions in the brand colour, instead of ad-hoc bold text.
 *  Exported so panels that don't use SettingsPanel (e.g. DetectorSettings) match.
 *  Typed as a plain style object so it composes inside an sx={[...]} array. */
export const sectionHeadingSx: SystemStyleObject<Theme> = {
    "& b": {
        display: "block", mt: 1, color: "primary.dark", fontSize: "0.78rem",
        fontWeight: 700, letterSpacing: ".05em", textTransform: "uppercase",
    },
};

/** The upload-result snackbar, usable on its own by panels that don't use SettingsPanel. */
export function UploadSnackbarView({ snackbar }: { snackbar?: UploadSnackbar }) {
    if (!snackbar) return null;
    return (
        <Snackbar open={snackbar.open} autoHideDuration={5000} onClose={snackbar.onClose}
                  sx={{ bottom: { xs: 80 } }}>
            <Alert onClose={snackbar.onClose} variant="filled"
                   severity={snackbar.success ? "success" : "error"} sx={{ width: "100%" }}>
                {snackbar.success ? "Ok!" : snackbar.message}
            </Alert>
        </Snackbar>
    );
}

/** A title with an optional "unsaved changes" marker. */
export function PanelTitle({ title, variant = "h6", dirty }: { title: string; variant?: TypographyProps["variant"]; dirty?: boolean }) {
    return (
        <Typography variant={variant} component="div">
            {title}
            {dirty && (
                <Tooltip title="Unsaved changes — upload to apply">
                    <Box component="span" sx={{ color: "warning.main", ml: 0.5 }}>●</Box>
                </Tooltip>
            )}
        </Typography>
    );
}

type SettingsPanelProps = {
    title?: string;
    titleVariant?: TypographyProps["variant"];
    dirty?: boolean;
    onUpload?: () => void;
    uploadText?: string;
    uploadDisabled?: boolean;
    /** Further controls shown next to the Upload button. */
    actions?: ReactNode;
    snackbar?: UploadSnackbar;
    sx?: SxProps<Theme>;
    spacing?: number;
    children: ReactNode;
};

/**
 * Consistent shell for the expert configuration panels: a padded Paper, a title
 * (with an optional "unsaved changes" marker), the panel widgets, an optional
 * Upload button (with optional further actions beside it), and the upload result snackbar.
 */
function SettingsPanel({
    title,
    titleVariant = "h6",
    dirty,
    onUpload,
    uploadText = "Upload",
    uploadDisabled,
    actions,
    snackbar,
    sx,
    spacing = 3,
    children,
}: SettingsPanelProps) {
    return (
        <Paper sx={[{ width: "100%", overflow: "hidden" }, ...(Array.isArray(sx) ? sx : [sx])]}>
            {title !== undefined && (
                <>
                    <Box sx={panelHeaderSx}>
                        <PanelTitle title={title} variant={titleVariant} dirty={dirty} />
                    </Box>
                    <Divider />
                </>
            )}
            <Stack spacing={spacing} alignItems="center" sx={[{ p: 3, textAlign: "center" }, sectionHeadingSx]}>
                {children}
                {onUpload && (
                    <Stack direction="row" spacing={2} alignItems="center">
                        <Button variant="contained" color={dirty ? "warning" : "primary"} disableElevation
                                onClick={onUpload} disabled={uploadDisabled}>
                            {uploadText}
                        </Button>
                        {actions}
                    </Stack>
                )}
            </Stack>
            <UploadSnackbarView snackbar={snackbar} />
        </Paper>
    );
}

export default SettingsPanel;
