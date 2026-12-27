/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {Box, Typography, useTheme} from "@mui/material";
import {useQuery} from "@tanstack/react-query";
import {plot_type, rugnux_live_status} from "../client";
import {getPreviewPlotOptions} from "../client/@tanstack/react-query.gen";
import Plot from "./Plot";
import {livePalette} from "../livePalette";

// The collection image by image, in two small panels on one image axis: the spots found and the background
// of every image as the broker's spot finder saw them (the receiver's plots), and what the merge made of the
// frames - rotation: the per-image scale factor of the merge with the stretches it downgraded (amber) or
// rejected (red) as bands over both panels, each with the reason it saw; serial: the indexing rate. The
// second panel is empty until there is a merge.

const PLOT_MARGIN = {t: 6, b: 26, l: 46, r: 46};

// Points of one receiver plot, polled while the run is on; coarser bins on a long serial collection
function useCollectionPlot(type: plot_type, s: rugnux_live_status) {
    const binning = Math.max(1, Math.ceil(s.images_expected / 3000));
    const {data} = useQuery({
        ...getPreviewPlotOptions({query: {type, binning}}),
        refetchInterval: s.state === "Running" ? 2000 : false,
    });
    const p = data?.plot?.[0];
    return p && p.x.length > 0 ? {x: p.x, y: p.y} : undefined;
}

function Empty({text}: { text: string }) {
    return <Typography sx={{m: "auto", color: "text.disabled", fontSize: "0.85rem"}}>{text}</Typography>;
}

function RugnuxCollectionPlots({s, height}: { s: rugnux_live_status, height: number }) {
    const theme = useTheme();
    const pal = livePalette(theme.palette.mode);
    // type that grows with the strip, so a 4k screen does not get 11 px labels, within the margins' room
    const size = Math.round(Math.min(13, Math.max(10, height / 15)));
    const font = {color: theme.palette.text.secondary, size};
    const axis = {gridcolor: pal.grid, zerolinecolor: pal.grid, tickfont: {size: size - 1}};
    const title = (text: string, color: string) => ({text, standoff: 4, font: {size: size - 1, color}});
    const spots = useCollectionPlot(plot_type.SPOT_COUNT, s);
    const bkg = useCollectionPlot(plot_type.BKG_ESTIMATE, s);
    const indexing = useCollectionPlot(plot_type.INDEXING_RATE, s);
    const scales = s.frame_scales;
    const images = Math.max(s.images_expected, s.images_received, 1);
    // Before the first point: the images are in but not yet looked at - a serial run holds them for the
    // pre-pass, a rotation run's per-image values come with rugnux's first pass
    const noPoints = s.state !== "Running" ? "no images analysed"
        : s.images_received === 0 ? "waiting for images"
            : s.stills ? `${s.images_received.toLocaleString()} images held for the pre-pass`
                : `${s.images_received.toLocaleString()} images in · spots and background with rugnux's first pass`;

    const common = {paper_bgcolor: "rgba(0,0,0,0)", plot_bgcolor: "rgba(0,0,0,0)", font, height, margin: PLOT_MARGIN,
        showlegend: false, xaxis: {...axis, range: [0, images - 1], title: {text: "image", standoff: 2, font: {size: size - 1}}}};
    const config = {responsive: true, displayModeBar: false};
    const panelSx = {display: "flex", minWidth: 0, bgcolor: pal.panel, borderRadius: 1, height};

    // amber and red bands where the merge downgraded or rejected the frames, their reason written over them
    const bands = (s.frame_ranges ?? []).map(r => ({
        type: "rect" as const, xref: "x" as const, yref: "paper" as const, x0: r.first_image - 0.5, x1: r.last_image + 0.5, y0: 0, y1: 1,
        fillcolor: r.disposition === "rejected" ? pal.bands.rejected : pal.bands.downgraded, line: {width: 0}, layer: "below" as const,
    }));
    const bandLabels = (s.frame_ranges ?? []).map(r => ({
        x: (r.first_image + r.last_image) / 2, y: 1, xref: "x" as const, yref: "paper" as const, yanchor: "top" as const,
        text: r.reason || r.disposition, showarrow: false, font: {size: size - 2, color: r.disposition === "rejected" ? pal.serious : pal.attention},
    }));

    return (
        <Box sx={{display: "grid", gridTemplateColumns: {xs: "1fr", sm: "1fr 1fr"}, gap: 1.5}}>
            <Box sx={panelSx}>
                {spots || bkg
                    ? <Plot style={{width: "100%", height}} config={config}
                            data={[
                                ...(spots ? [{x: spots.x, y: spots.y, type: "scatter" as const, mode: "lines" as const, name: "spots",
                                    line: {color: pal.traces[0], width: 1.2}}] : []),
                                ...(bkg ? [{x: bkg.x, y: bkg.y, type: "scatter" as const, mode: "lines" as const, name: "background",
                                    yaxis: "y2", line: {color: pal.traces[1], width: 1.2}}] : []),
                            ]}
                            layout={{...common, uirevision: "collection", shapes: bands,
                                yaxis: {...axis, rangemode: "tozero", title: title("spots", pal.traces[0])},
                                yaxis2: {overlaying: "y", side: "right", rangemode: "tozero", showgrid: false, tickfont: {size: size - 1},
                                    title: title("background", pal.traces[1])}}}/>
                    : <Empty text={noPoints}/>}
            </Box>
            <Box sx={panelSx}>
                {s.stills
                    ? (indexing
                        ? <Plot style={{width: "100%", height}} config={config}
                                data={[{x: indexing.x, y: indexing.y, type: "scatter", mode: "lines", name: "indexed", line: {color: pal.traces[2], width: 1.2}}]}
                                layout={{...common, uirevision: "indexing",
                                    yaxis: {...axis, range: [0, 1], title: title("indexed", pal.traces[2])}}}/>
                        : <Empty text="after the pre-pass"/>)
                    : (scales && scales.length > 0
                        ? <Plot style={{width: "100%", height}} config={config}
                                data={[{x: scales.map((_, i) => i), y: scales.map(g => g > 0 ? g : null), type: "scatter", mode: "lines",
                                    name: "scale", line: {color: pal.traces[2], width: 1.2}, connectgaps: false}]}
                                layout={{...common, uirevision: "scales", shapes: bands, annotations: bandLabels,
                                    yaxis: {...axis, rangemode: "tozero", title: title("scale", pal.traces[2])}}}/>
                        : <Empty text="scale and rejected frames after the run"/>)}
            </Box>
        </Box>
    );
}

export default RugnuxCollectionPlots;
