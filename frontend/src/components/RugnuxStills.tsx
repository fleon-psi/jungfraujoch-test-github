/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {Box, Chip, LinearProgress, Stack, Table, TableBody, TableCell, TableHead, TableRow, Typography} from "@mui/material";
import {alpha} from "@mui/material/styles";
import {rugnux_live_stills} from "../client";

// Serial frames analysed on the GPU: the pre-pass on the first images - the beam
// centre, distance and mask the whole collection is analysed with - and the analysis since.

const PREPASS_COLOUR = {Holding: "default", Running: "primary", Done: "success", Failed: "error"} as const;

function Tile({label, value, sub}: { label: string, value: string, sub?: string }) {
    return (
        <Box sx={{p: 1.5, borderRadius: 2, border: "1px solid", bgcolor: t => alpha(t.palette.primary.main, 0.08),
            borderColor: t => alpha(t.palette.primary.main, 0.2)}}>
            <Typography sx={{fontSize: "0.75rem", fontWeight: 700, letterSpacing: ".06em", textTransform: "uppercase",
                color: "primary.main"}}>
                {label}
            </Typography>
            <Typography sx={{fontSize: "1.2rem", fontWeight: 700, color: "primary.main"}}>{value}</Typography>
            {sub && <Typography sx={{fontSize: "0.85rem", color: "text.secondary"}}>{sub}</Typography>}
        </Box>
    );
}

function signed(x: number, digits: number) {
    return (x >= 0 ? "+" : "") + x.toFixed(digits);
}

function RugnuxStills({st}: { st: rugnux_live_stills }) {
    const decided = st.beam_x_pxl !== undefined && st.beam_y_pxl !== undefined;
    const shift = decided ? Math.hypot(st.beam_x_pxl! - st.file_beam_x_pxl, st.beam_y_pxl! - st.file_beam_y_pxl) : undefined;
    const indexed = st.images_analysed > 0 ? 100 * st.images_indexed / st.images_analysed : undefined;
    const fmt = (n?: number) => n === undefined ? "—" : n.toLocaleString();

    return (
        <Stack spacing={2}>
            <Stack direction="row" spacing={2} alignItems="center" flexWrap="wrap" useFlexGap>
                <Typography sx={{fontWeight: 700, fontSize: "1.25rem"}}>Pre-pass</Typography>
                <Chip label={st.prepass} color={PREPASS_COLOUR[st.prepass]}/>
                <Typography color="text.secondary">
                    {st.prepass === "Holding" && `holding ${st.images_held} / ${st.images_needed} images`}
                    {st.prepass === "Running" && `on the first ${st.images_held} images`}
                    {st.prepass_s !== undefined && `on ${st.images_held} images in ${st.prepass_s.toFixed(1)} s`}
                    {st.prepass === "Failed" && " · the stated beam centre and mask are used"}
                </Typography>
            </Stack>
            {st.prepass === "Holding" &&
                <LinearProgress variant="determinate" value={100 * st.images_held / Math.max(1, st.images_needed)}
                                sx={{height: 10, borderRadius: 5}}/>}
            {st.prepass === "Running" && <LinearProgress sx={{height: 10, borderRadius: 5}}/>}

            <Table size="small">
                <TableHead>
                    <TableRow>
                        <TableCell/>
                        <TableCell align="right">Stated</TableCell>
                        <TableCell align="right">Pre-pass</TableCell>
                        <TableCell align="right">Shift</TableCell>
                    </TableRow>
                </TableHead>
                <TableBody>
                    <TableRow>
                        <TableCell component="th" scope="row">Beam centre (px)</TableCell>
                        <TableCell align="right">{st.file_beam_x_pxl.toFixed(2)}, {st.file_beam_y_pxl.toFixed(2)}</TableCell>
                        <TableCell align="right" sx={{fontWeight: 700}}>
                            {decided ? `${st.beam_x_pxl!.toFixed(2)}, ${st.beam_y_pxl!.toFixed(2)}` : "—"}
                        </TableCell>
                        <TableCell align="right">
                            {decided ? `${signed(st.beam_x_pxl! - st.file_beam_x_pxl, 2)}, ${signed(st.beam_y_pxl! - st.file_beam_y_pxl, 2)} (${shift!.toFixed(2)} px)` : "—"}
                        </TableCell>
                    </TableRow>
                    <TableRow>
                        <TableCell component="th" scope="row">Detector distance (mm)</TableCell>
                        <TableCell align="right">{st.file_distance_mm.toFixed(2)}</TableCell>
                        <TableCell align="right" sx={{fontWeight: 700}}>
                            {st.distance_mm !== undefined ? st.distance_mm.toFixed(2) : "—"}
                        </TableCell>
                        <TableCell align="right">
                            {st.distance_mm !== undefined ? `${signed(st.distance_mm - st.file_distance_mm, 2)} mm` : "—"}
                        </TableCell>
                    </TableRow>
                </TableBody>
            </Table>

            <Box sx={{display: "grid", gridTemplateColumns: "repeat(auto-fill, minmax(200px, 1fr))", gap: 1.5}}>
                <Tile label="Beam-stop shadow" value={`${fmt(st.shadow_pixels)} px`}/>
                <Tile label="Bad pixels" value={`${fmt(st.bad_pixels)} px`} sub="hot, dead, error value"/>
                <Tile label="Indexed" value={indexed !== undefined ? `${indexed.toFixed(1)} %` : "—"}
                      sub={`${st.images_indexed.toLocaleString()} of ${st.images_analysed.toLocaleString()} images`}/>
                <Tile label="GPU analysis" value={st.analysis_rate_hz !== undefined ? `${st.analysis_rate_hz.toFixed(0)} Hz` : "—"}
                      sub="since the pre-pass"/>
            </Box>
            <Typography sx={{fontSize: "0.85rem", color: "text.secondary"}}>
                Every image is analysed with the pre-pass's beam centre, distance and mask; images arriving
                during the pre-pass are held and analysed after it.
            </Typography>
        </Stack>
    );
}

export default RugnuxStills;
