/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {useEffect, useRef, useState} from "react";
import {Box, Typography, useTheme} from "@mui/material";
import {rugnux_live_shell} from "../client";
import Plot from "./Plot";
import {livePalette} from "../livePalette";

// Completeness and CC1/2 by resolution shell, the two columns of rugnux's shell table read first, one panel each,
// one under the other on one axis: labelled once, under the lower panel - or side by side (row), each on its own
// axis, as panels like the collection's. Each shell is drawn at 1/d^2 of its
// d_min, the axis labelled in d at round values - as many as the panel's width holds - and the resolution of the
// merge is a dashed line, named once, on the upper panel: where the CC1/2 fall-off is fitted, which the written
// range (the end of the axis) deliberately reaches a shell beyond; without a fit, the written limit itself.
// Drawn like the plots of the data collection (MultiLinePlotWrapper): Plotly's own colours and font, a faint grid.

const PANELS: { title: string, value: (sh: rugnux_live_shell) => number | undefined, colour: string }[] = [
    {title: "Completeness [%]", value: sh => sh.completeness, colour: "#1f77b4"},
    {title: "CC\u00bd [%]", value: sh => sh.cc_half, colour: "#ff7f0e"},
];

// The d values the axis may be labelled at
const D_TICKS = [0.7, 0.8, 0.9, 1, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.8, 2, 2.2, 2.5, 3, 3.5, 4, 5, 6, 8, 10, 20];
const MARGIN = {t: 36, b: 22, l: 44, r: 12};
const AXIS_TITLE = 18;
const TICK_SPACING_PX = 44;

// Width of an element in px, kept up to date as the page resizes: how many labels the axis can hold.
function useWidth() {
    const ref = useRef<HTMLDivElement>(null);
    const [width, setWidth] = useState(0);
    useEffect(() => {
        if (!ref.current)
            return;
        const observer = new ResizeObserver(entries => setWidth(entries[0].contentRect.width));
        observer.observe(ref.current);
        return () => observer.disconnect();
    }, []);
    return [ref, width] as const;
}

// The round d values in [x0, x1] (as 1/d^2), from the fine end, each at least TICK_SPACING_PX from the one before
function dTicks(x0: number, x1: number, widthPx: number) {
    const px = (d: number) => (1 / (d * d) - x0) / (x1 - x0) * widthPx;
    const ticks: number[] = [];
    for (const d of D_TICKS) {
        if (px(d) < 0 || px(d) > widthPx)
            continue;
        if (ticks.length === 0 || px(ticks[ticks.length - 1]) - px(d) >= TICK_SPACING_PX)
            ticks.push(d);
    }
    return ticks;
}

// height: of each panel in px; d_min: the written limit of the merge; fit: where its CC1/2 fall-off is fitted
function RugnuxShellPlots({shells, d_min, fit, merge, row, height = 300}:
                              { shells: rugnux_live_shell[], d_min?: number, fit?: number, merge?: string, row?: boolean, height?: number }) {
    const theme = useTheme();
    const grid = theme.palette.mode === "dark" ? "rgba(255,255,255,.12)" : "#eee";
    const [ref, width] = useWidth();
    const panelWidth = row ? (width - 12) / 2 : width;
    const x = shells.map(sh => 1 / (sh.d_min * sh.d_min));
    const limit = fit ?? d_min;
    const cut = limit !== undefined ? 1 / (limit * limit) : undefined;
    const x0 = 0;
    const x1 = 1.03 * Math.max(x[x.length - 1], d_min !== undefined ? 1 / (d_min * d_min) : 0, cut ?? 0);
    const ticks = dTicks(x0, x1, Math.max(panelWidth - MARGIN.l - MARGIN.r, 100));

    return (
        <Box ref={ref} sx={row ? {display: "grid", gridTemplateColumns: "1fr 1fr", gap: 1.5,
            "& > *": {bgcolor: livePalette(theme.palette.mode).panel, borderRadius: 1}} : undefined}>
            {merge && <Typography color="text.secondary" sx={{mb: 1}}>Merge of {merge}</Typography>}
            {PANELS.map((panel, i) => {
                if (!shells.some(sh => panel.value(sh) !== undefined))
                    return null;
                // the axis is named under the lower panel; side by side, under each, within the panel's height
                const lower = row || i === PANELS.length - 1;
                const panelHeight = lower && !row ? height + AXIS_TITLE : height;
                return (
                    <Plot key={panel.title}
                          style={{width: "100%", height: panelHeight}}
                          data={[{
                              x: x,
                              y: shells.map(sh => {
                                  const v = panel.value(sh);
                                  return v === undefined ? null : 100 * v;
                              }),
                              text: shells.map(sh => `${sh.d_max.toFixed(2)}-${sh.d_min.toFixed(2)} Å`),
                              type: "scatter" as const,
                              mode: "lines" as const,
                              line: {color: panel.colour, width: 2},
                              hovertemplate: "%{text}: %{y:.1f} %<extra></extra>",
                          }]}
                          layout={{
                              title: {text: panel.title, font: {size: 14}},
                              height: panelHeight,
                              margin: lower ? {...MARGIN, b: MARGIN.b + AXIS_TITLE} : MARGIN,
                              paper_bgcolor: "rgba(0,0,0,0)",
                              plot_bgcolor: "rgba(0,0,0,0)",
                              font: {color: theme.palette.text.secondary},
                              showlegend: false,
                              xaxis: {
                                  title: lower ? {text: "Resolution [&#8491;]", standoff: 4} : undefined, tickangle: 0,
                                  range: [x0, x1], gridcolor: grid, zerolinecolor: grid,
                                  tickvals: ticks.map(d => 1 / (d * d)),
                                  ticktext: ticks.map(d => String(d)),
                              },
                              yaxis: {range: [0, 105], tickvals: [0, 25, 50, 75, 100], gridcolor: grid, zerolinecolor: grid},
                              shapes: cut !== undefined ? [{type: "line" as const, xref: "x" as const, yref: "paper" as const,
                                  x0: cut, x1: cut, y0: 0, y1: 1,
                                  line: {color: theme.palette.text.secondary, width: 1.5, dash: "dash" as const}}] : [],
                              annotations: cut !== undefined && i === 0 ? [{x: cut, y: 0.04, xref: "x" as const, yref: "paper" as const,
                                  xanchor: "right" as const, yanchor: "bottom" as const, showarrow: false,
                                  text: `${fit !== undefined ? "CC½ fit" : "limit"} ${limit!.toFixed(2)} Å `,
                                  font: {size: 12, color: theme.palette.text.secondary}}] : [],
                              uirevision: "shells",
                          }}
                          config={{responsive: true, displayModeBar: false}}/>
                );
            })}
        </Box>
    );
}

export default RugnuxShellPlots;
