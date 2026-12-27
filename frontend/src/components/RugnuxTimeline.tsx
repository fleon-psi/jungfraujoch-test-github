/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {useEffect, useRef, useState} from "react";
import {Box, Tooltip, Typography} from "@mui/material";
import {keyframes} from "@mui/system";
import {indigo, lime, lightBlue, orange, grey, deepOrange} from "@mui/material/colors";
import {rugnux_live_status} from "../client";
import {lastImageTime} from "./RugnuxParts";

// The overlap of collection and processing on one time axis (seconds since the first image, as the
// broker's puller took it off the socket): the
// detector lane fills while images arrive, the rugnux lane shows its steps where they ran, and the
// gap between "last image" and "all written" is the headline latency.

const stripes = keyframes`
    from { background-position: 0 0; }
    to { background-position: 40px 0; }
`;

const runningSx = {
    backgroundImage: "linear-gradient(135deg, rgba(255,255,255,.28) 25%, transparent 25%, transparent 50%, "
        + "rgba(255,255,255,.28) 50%, rgba(255,255,255,.28) 75%, transparent 75%, transparent)",
    backgroundSize: "40px 40px",
    animation: `${stripes} 1s linear infinite`,
};

const STEP_COLOURS = [indigo[500], indigo[300], indigo[700], lightBlue[700], indigo[400], lightBlue[800]];

const LABEL_WIDTH = 120;
const LANE_HEIGHT = 64;
const AXIS_HEIGHT = 28;
const MARKER_ROW = 28;

// Rough rendered width of a label in px; enough to decide whether it fits and where it goes.
const textWidth = (text: string, pxPerChar: number) => text.length * pxPerChar;

// Width of an element in px, kept up to date as the page resizes.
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

function niceStep(span: number) {
    for (const s of [1, 2, 5, 10, 20, 30, 60, 120])
        if (span / s <= 12)
            return s;
    return 300;
}

type MarkerSpec = { x: number, colour: string, label: string, dashed?: boolean };

// Labels that would overlap go up one row each: the first row whose last label ends left of this one.
function markerRows(markers: MarkerSpec[], width: number) {
    const rowEnds: number[] = [];
    return markers.map(m => {
        const half = (textWidth(m.label, 8.5) + 16) / 2;
        const centre = m.x / 100 * width;
        let row = rowEnds.findIndex(end => centre - half > end + 6);
        if (row < 0) {
            row = rowEnds.length;
            rowEnds.push(0);
        }
        rowEnds[row] = centre + half;
        return row;
    });
}

function Marker({x, colour, label, top, dashed}: MarkerSpec & { top: number }) {
    return (
        <Box sx={{position: "absolute", left: `${x}%`, top, bottom: AXIS_HEIGHT, pointerEvents: "none"}}>
            <Box sx={{position: "absolute", top: 0, bottom: 0, left: -1.5, width: 0, zIndex: 1,
                borderLeft: `3px ${dashed ? "dashed" : "solid"} ${colour}`}}/>
            <Box sx={{position: "absolute", top: 0, left: 0, transform: "translate(-50%, -100%)", zIndex: 4,
                bgcolor: colour, color: "#fff", px: 1, py: 0.25, borderRadius: 1, whiteSpace: "nowrap",
                fontSize: "0.85rem", fontWeight: 700, boxShadow: 1}}>
                {label}
            </Box>
        </Box>
    );
}

// outside the bar the label is opaque, so the "now" line passing behind it does not cross the text
function DetectorLabel({text, outside}: { text: string, outside?: boolean }) {
    return (
        <Typography sx={{position: "relative", zIndex: 2, fontWeight: 700, fontSize: "1.1rem",
            color: "rgba(0,0,0,.85)", whiteSpace: "nowrap", bgcolor: outside ? "rgba(255,255,255,.9)" : "rgba(255,255,255,.55)",
            px: 1, borderRadius: 1}}>
            {text}
        </Typography>
    );
}

// deadline_s: the configured cutoff after the last image, 0 = none
function RugnuxTimeline({s, deadline_s}: { s: rugnux_live_status, deadline_s: number }) {
    const lastImage = lastImageTime(s);
    const collecting = lastImage === undefined && s.state === 'Running';
    const collectionEnd = lastImage ?? s.elapsed_s;
    // n images span n - 1 intervals from the first to the last
    const rate = s.images_received > 1 && collectionEnd > 0 ? (s.images_received - 1) / collectionEnd : 0;
    // Until a rate is measured, the collection's set-up length stands in for it
    const expectedEnd = rate > 0 ? (s.images_expected - 1) / rate : (s.expected_collection_s ?? 0);
    // While collecting, the axis spans at least the set-up length, so it does not rescale as images
    // arrive; an older broker does not send it, and then 10 s is the floor as before.
    const floor = s.expected_collection_s === undefined ? 10 : collecting ? s.expected_collection_s : 0;

    const done = s.state !== 'Running';
    // The deadline matters only while the analysis runs; once it is over the axis is the run's own.
    const deadline = !done && lastImage !== undefined && deadline_s > 0 ? lastImage + deadline_s : undefined;
    const span = Math.max(s.elapsed_s, expectedEnd, deadline ?? 0, floor, 1) * 1.06;
    const pct = (t: number) => 100 * Math.min(Math.max(t, 0), span) / span;
    const tick = niceStep(span);
    const ticks = Array.from({length: Math.floor(span / tick) + 1}, (_, i) => i * tick);

    const latency = s.last_image_to_written_s;

    const [laneRef, laneWidth] = useWidth();
    const detectorText = `${s.images_received} / ${s.images_expected} images${rate > 0 ? ` · ${rate.toFixed(0)} Hz` : ""}`;
    const detectorInside = pct(collectionEnd) / 100 * laneWidth >= textWidth(detectorText, 11) + 48;

    const markers: MarkerSpec[] = [];
    if (s.probe_s !== undefined)
        markers.push({x: pct(s.probe_s), label: `probe ${s.probe_s.toFixed(1)} s`,
            colour: s.probe.startsWith("no lattice") ? orange[800] : lightBlue[800]});
    if (lastImage !== undefined)
        markers.push({x: pct(lastImage), dashed: true, colour: grey[500], label: "last image"});
    if (deadline !== undefined && s.cut !== 'deadline')
        markers.push({x: pct(deadline), dashed: true, colour: deepOrange[700], label: `deadline ${deadline.toFixed(1)} s`});
    if (s.cut && s.cut_s !== undefined)
        markers.push({x: pct(s.cut_s), colour: deepOrange[900], label: `${s.cut} cut ${s.cut_s.toFixed(1)} s`});
    if (!done)
        markers.push({x: pct(s.elapsed_s), colour: "#d32f2f", label: "now"});
    markers.sort((a, b) => a.x - b.x);
    const rows = markerRows(markers, laneWidth);
    const rowCount = Math.max(1, ...rows.map(r => r + 1));

    return (
        <Box sx={{display: "flex", pt: `${48 + (rowCount - 1) * MARKER_ROW}px`, pb: latency !== undefined ? 6 : 1}}>
            <Box sx={{width: LABEL_WIDTH, flexShrink: 0}}>
                {["Detector", "Rugnux"].map((l, i) => (
                    <Box key={l} sx={{height: LANE_HEIGHT, mb: i === 0 ? 1.5 : 0, display: "flex", alignItems: "center"}}>
                        <Typography sx={{fontWeight: 700, fontSize: "1.1rem", color: "primary.dark"}}>{l}</Typography>
                    </Box>
                ))}
            </Box>

            <Box ref={laneRef} sx={{position: "relative", flexGrow: 1, minWidth: 0}}>
                {/* grid lines */}
                {ticks.map(t => (
                    <Box key={t} sx={{position: "absolute", left: `${pct(t)}%`, top: 0,
                        height: 2 * LANE_HEIGHT + 12, borderLeft: "1px solid", borderColor: "divider"}}/>
                ))}

                {/* detector lane */}
                <Box sx={{position: "relative", height: LANE_HEIGHT, mb: 1.5, bgcolor: "action.hover", borderRadius: 2}}>
                    <Box sx={{position: "absolute", left: 0, top: 0, bottom: 0, width: `${pct(collectionEnd)}%`,
                        bgcolor: lime[600], borderRadius: 2, display: "flex", alignItems: "center", px: 2,
                        overflow: "hidden", ...(collecting && runningSx)}}>
                        {detectorInside && <DetectorLabel text={detectorText}/>}
                    </Box>
                    {!detectorInside && (
                        <Box sx={{position: "absolute", left: `calc(${pct(collectionEnd)}% + 8px)`, top: 0, bottom: 0,
                            display: "flex", alignItems: "center"}}>
                            <DetectorLabel text={detectorText} outside/>
                        </Box>
                    )}
                    {collecting && expectedEnd > collectionEnd && (
                        <Box sx={{position: "absolute", left: `${pct(collectionEnd)}%`, top: 0, bottom: 0,
                            width: `${pct(expectedEnd) - pct(collectionEnd)}%`,
                            border: `2px dashed ${lime[700]}`, borderLeft: "none", borderRadius: "0 8px 8px 0"}}/>
                    )}
                </Box>

                {/* rugnux lane */}
                <Box sx={{position: "relative", height: LANE_HEIGHT, bgcolor: "action.hover", borderRadius: 2}}>
                    {s.steps.map((step, i) => {
                        const open = step.duration_s === undefined;
                        const end = open ? s.elapsed_s : step.started_s + step.duration_s!;
                        const width = Math.max(pct(end) - pct(step.started_s), 0.4);
                        // a title squeezed to its first letter says nothing - the tooltip has it then
                        const showTitle = width / 100 * laneWidth >= Math.min(textWidth(step.title, 8.5) + 12, 72);
                        return (
                            <Tooltip key={i} arrow title={
                                <Box>
                                    <b>{step.title}</b> · {open ? "running" : `${step.duration_s!.toFixed(1)} s`}
                                    {step.notes.map((n, j) => <div key={j}>{n}</div>)}
                                </Box>}>
                                <Box sx={{position: "absolute", left: `${pct(step.started_s)}%`, width: `${width}%`,
                                    top: 0, bottom: 0, bgcolor: STEP_COLOURS[i % STEP_COLOURS.length],
                                    borderRight: "2px solid #fff", display: "flex", alignItems: "center",
                                    justifyContent: "center", overflow: "hidden", px: 0.5,
                                    borderRadius: i === 0 ? "8px 0 0 8px" : 0,
                                    ...(open && !done && runningSx),
                                    ...(i === s.steps.length - 1 && {borderTopRightRadius: 8, borderBottomRightRadius: 8})}}>
                                    {showTitle && <Typography sx={{position: "relative", zIndex: 2, color: "#fff", fontWeight: 600,
                                        fontSize: "0.9rem", whiteSpace: "nowrap", overflow: "hidden", textOverflow: "ellipsis"}}>
                                        {step.title}
                                    </Typography>}
                                </Box>
                            </Tooltip>
                        );
                    })}
                </Box>

                {/* axis */}
                <Box sx={{position: "relative", height: AXIS_HEIGHT}}>
                    {ticks.map(t => (
                        <Typography key={t} sx={{position: "absolute", left: `${pct(t)}%`, transform: "translateX(-50%)",
                            fontSize: "0.85rem", color: "text.secondary"}}>
                            {t} s
                        </Typography>
                    ))}
                </Box>

                {/* markers */}
                {markers.map((m, i) => <Marker key={m.label} {...m} top={-8 - rows[i] * MARKER_ROW}/>)}

                {/* latency bracket */}
                {latency !== undefined && lastImage !== undefined && (
                    <Box sx={{position: "absolute", left: `${pct(lastImage)}%`, width: `${pct(lastImage + latency) - pct(lastImage)}%`,
                        top: 2 * LANE_HEIGHT + 12 + AXIS_HEIGHT, height: 14,
                        borderBottom: `4px solid ${lime[700]}`, borderLeft: `4px solid ${lime[700]}`,
                        borderRight: `4px solid ${lime[700]}`, borderRadius: "0 0 8px 8px"}}>
                        <Typography sx={{position: "absolute", right: 0, top: "100%", mt: 0.5, fontWeight: 800,
                            fontSize: "1.4rem", color: t => t.palette.mode === "dark" ? lime[300] : lime[900], whiteSpace: "nowrap"}}>
                            +{latency.toFixed(1)} s → all written
                        </Typography>
                    </Box>
                )}
            </Box>
        </Box>
    );
}

export default RugnuxTimeline;
