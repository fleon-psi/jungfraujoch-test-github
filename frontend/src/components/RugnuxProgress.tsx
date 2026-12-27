/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {useEffect, useRef, useState} from "react";
import {Box, Tooltip, Typography, useTheme} from "@mui/material";
import {keyframes} from "@mui/system";
import {rugnux_live_status, rugnux_live_step} from "../client";
import {lastImageTime} from "./RugnuxParts";
import {inkOn, LivePalette, livePalette} from "../livePalette";

// The detector's and rugnux's progress one under the other on one time axis (seconds since the first image):
// the detector's bar fills as images arrive, up to the collection's expected end; rugnux's bar is its steps,
// one segment each, as wide as the step took - the running one growing to "now" - so what takes how long is
// read off the bar. Each kind of step has a tag of a few letters and a colour of its own, the same on every
// pass and on the strip under the bars that gives each kind its time; the full titles are on hover. The last
// image and the deadline are lines across both bars. The axis spans the collection and the deadline after it
// from the start and keeps that scale: nothing moves under the eye as the run goes, and it extends only once
// the run is past it.

const stripes = keyframes`
    from { background-position: 0 0; }
    to { background-position: 40px 0; }
`;
const pulse = keyframes`
    0%, 100% { opacity: 1; }
    50% { opacity: .5; }
`;

const runningSx = {
    backgroundImage: "linear-gradient(135deg, rgba(255,255,255,.25) 25%, transparent 25%, transparent 50%, "
        + "rgba(255,255,255,.25) 50%, rgba(255,255,255,.25) 75%, transparent 75%, transparent)",
    backgroundSize: "40px 40px",
    animation: `${stripes} 1s linear infinite`,
    "@media (prefers-reduced-motion: reduce)": {animation: "none"},
};

// The step's tag from its title; a title no row knows is its first word.
const TAGS: [RegExp, string][] = [
    [/^pre-?(scan|pass)/i, "Pre"], [/spot/i, "Spots"], [/index/i, "Idx"], [/integrat/i, "Int"], [/gpu analysis/i, "GPU"],
    [/scaling/i, "Scale"], [/^merge/i, "Merge"], [/molecular replacement/i, "MR"], [/geometry refinement/i, "Geom"],
    [/refinement/i, "Ref"], [/validation/i, "Val"], [/analys/i, "Chk"], [/writ/i, "Out"], [/distance/i, "Dist"],
    [/doubled-cell/i, "Cell"], [/calibration/i, "Cal"], [/reading/i, "Read"],
];
const tagOf = (title: string) => TAGS.find(([re]) => re.test(title))?.[1] ?? title.split(/[\s,]/)[0].slice(0, 6);

// One colour per kind of step (livePalette: Okabe-Ito, which keeps its kinds apart for colour-blind readers
// too); a kind not in the table takes the next free one.
function kindColours(steps: rugnux_live_step[], pal: LivePalette) {
    const colours: Record<string, string> = {...pal.kinds};
    let spare = 0;
    for (const st of steps) {
        const tag = tagOf(st.title);
        if (!(tag in colours))
            colours[tag] = pal.spare[spare++ % pal.spare.length];
    }
    return colours;
}

const BAR = 20;
const GAP = 6;
const AXIS = 16;

const LABEL_SX = {fontSize: "0.7rem", fontWeight: 700, letterSpacing: ".1em", textTransform: "uppercase" as const,
    whiteSpace: "nowrap" as const, lineHeight: `${BAR}px`};

function niceStep(span: number) {
    for (const s of [1, 2, 5, 10, 20, 30, 60, 120])
        if (span / s <= 10)
            return s;
    return 300;
}

// Width of an element in px, kept up to date as the page resizes: whether a segment can carry its title.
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

const seconds = (t: number) => `${t.toFixed(1)} s`;

function RugnuxProgress({s, deadline_s}: { s: rugnux_live_status, deadline_s: number }) {
    const pal = livePalette(useTheme().palette.mode);
    const running = s.state === "Running";
    const lastImage = lastImageTime(s);
    const collecting = running && lastImage === undefined;
    const collectionEnd = lastImage ?? s.elapsed_s;
    // n images span n - 1 intervals from the first to the last
    const rate = s.images_received > 1 && collectionEnd > 0 ? (s.images_received - 1) / collectionEnd : 0;
    const expectedEnd = rate > 0 ? (s.images_expected - 1) / rate : (s.expected_collection_s ?? 0);
    // The collection as set up, as the rate measures it, or as it was (an older broker sends no set-up length)
    const collection = Math.max(expectedEnd, lastImage ?? 0, s.expected_collection_s ?? 10);
    const deadline = lastImage !== undefined && deadline_s > 0 ? lastImage + deadline_s : undefined;
    const span = Math.max(s.elapsed_s, collection + deadline_s, 1) * 1.04;
    const pct = (t: number) => 100 * Math.min(Math.max(t, 0), span) / span;
    const tick = niceStep(span);
    const ticks = Array.from({length: Math.floor(span / tick) + 1}, (_, i) => i * tick);
    const [laneRef, laneWidth] = useWidth();

    const remaining = collecting && rate > 0 ? (s.images_expected - s.images_received) / rate : undefined;
    const detectorDetail = `${s.images_received.toLocaleString()} / ${s.images_expected.toLocaleString()}`
        + (rate > 0 ? ` · ${rate.toFixed(0)} Hz` : "") + (remaining !== undefined ? ` · ${remaining.toFixed(0)} s left` : "");
    const step = s.steps.length > 0 ? s.steps[s.steps.length - 1] : undefined;
    const rugnuxDetail = running
        ? (step ? step.title + (s.step_progress !== undefined ? ` · ${(100 * s.step_progress).toFixed(0)} %` : "") : "waiting")
        : s.cut ? `cut (${s.cut})` : `${s.steps.length} steps · ${seconds(s.elapsed_s)}`;

    const stepEnd = (i: number) => s.steps[i].duration_s === undefined ? s.elapsed_s : s.steps[i].started_s + s.steps[i].duration_s!;
    const colours = kindColours(s.steps, pal);
    const tags = s.steps.map(st => tagOf(st.title));
    // consecutive steps of one kind (the passes) as one chip, with their time together
    const kinds: { tag: string, titles: string[], seconds: number, open: boolean }[] = [];
    s.steps.forEach((st, i) => {
        const last = kinds[kinds.length - 1];
        const open = st.duration_s === undefined;
        const duration = open ? s.elapsed_s - st.started_s : st.duration_s!;
        if (last && last.tag === tags[i]) {
            last.titles.push(st.title);
            last.seconds += duration;
            last.open = open;
        } else
            kinds.push({tag: tags[i], titles: [st.title], seconds: duration, open});
    });

    // Below a wide window the details go under the bars, which take the whole width
    return (
        <Box sx={{display: "grid", gridTemplateColumns: {xs: "72px minmax(0, 1fr)", lg: "72px minmax(0, 1fr) auto"}, columnGap: 2, alignItems: "start"}}>
            {/* captions */}
            <Box sx={{display: "grid", rowGap: `${GAP}px`}}>
                <Typography sx={{...LABEL_SX, color: pal.collecting}}>Detector</Typography>
                <Typography sx={{...LABEL_SX, color: pal.processing}}>Rugnux</Typography>
            </Box>

            {/* the two bars on one axis, the axis under them */}
            <Box ref={laneRef} sx={{position: "relative"}}>
                <Box sx={{position: "relative", height: BAR, borderRadius: 1, bgcolor: pal.track, overflow: "hidden"}}>
                    <Box sx={{position: "absolute", left: 0, top: 0, bottom: 0, width: `${pct(collectionEnd)}%`, bgcolor: pal.collectingFill,
                        borderRadius: 1, transition: "width 400ms linear", ...(collecting && runningSx)}}/>
                    {collecting && expectedEnd > collectionEnd &&
                        <Box sx={{position: "absolute", left: `${pct(collectionEnd)}%`, width: `${pct(expectedEnd) - pct(collectionEnd)}%`,
                            top: 0, bottom: 0, border: `1px dashed ${pal.collecting}`, borderLeft: "none", borderRadius: "0 4px 4px 0"}}/>}
                </Box>
                <Box sx={{position: "relative", height: BAR, mt: `${GAP}px`, borderRadius: 1, bgcolor: pal.track, overflow: "hidden"}}>
                    {s.steps.map((st, i) => {
                        const open = st.duration_s === undefined;
                        const width = Math.max(pct(stepEnd(i)) - pct(st.started_s), 0.3);
                        const colour = colours[tags[i]];
                        // a pass after a pass of the same kind: a thin divider, the tag only on the first
                        const samePass = i > 0 && tags[i - 1] === tags[i];
                        const showTag = !samePass && width / 100 * laneWidth >= tags[i].length * 8 + 14;
                        return (
                            <Tooltip key={i} arrow title={`${st.title} · ${open ? "running" : seconds(st.duration_s!)}`}>
                                <Box sx={{position: "absolute", left: `${pct(st.started_s)}%`, width: `${width}%`, top: 0, bottom: 0,
                                    bgcolor: colour, borderLeft: samePass ? "1px solid rgba(0,0,0,.35)" : "1px solid rgba(0,0,0,.7)",
                                    display: "flex", alignItems: "center", px: 0.5, overflow: "hidden",
                                    ...(open && running && runningSx)}}>
                                    {showTag && <Typography noWrap sx={{fontSize: "0.72rem", fontWeight: 700, color: inkOn(colour), position: "relative", zIndex: 1}}>
                                        {tags[i]}
                                    </Typography>}
                                </Box>
                            </Tooltip>
                        );
                    })}
                </Box>
                {/* axis */}
                <Box sx={{position: "relative", height: AXIS}}>
                    {ticks.map(t => (
                        <Typography key={t} sx={{position: "absolute", left: `${pct(t)}%`, transform: "translateX(-50%)", top: 2,
                            fontSize: "0.65rem", color: "text.disabled", fontVariantNumeric: "tabular-nums"}}>
                            {t}{t === 0 ? " s" : ""}
                        </Typography>
                    ))}
                </Box>
                {/* lines across both bars */}
                {lastImage !== undefined &&
                    <Tooltip arrow title={`last image · ${seconds(lastImage)}`}>
                        <Box sx={{position: "absolute", left: `${pct(lastImage)}%`, top: -3, height: 2 * BAR + GAP + 6, width: 0,
                            borderLeft: "2px solid", borderColor: "text.secondary"}}/>
                    </Tooltip>}
                {deadline !== undefined &&
                    <Tooltip arrow title={`deadline · ${seconds(deadline)}`}>
                        <Box sx={{position: "absolute", left: `${pct(deadline)}%`, top: -3, height: 2 * BAR + GAP + 6, width: 0,
                            borderLeft: `2px dashed ${pal.attention}`}}/>
                    </Tooltip>}
            </Box>

            {/* details */}
            <Box sx={{display: "grid", rowGap: `${GAP}px`, textAlign: "right", gridColumn: {xs: "1 / 3", lg: "auto"}}}>
                <Typography noWrap sx={{fontSize: "0.85rem", lineHeight: `${BAR}px`, color: "text.secondary", fontVariantNumeric: "tabular-nums"}}>
                    {detectorDetail}
                </Typography>
                <Typography noWrap sx={{fontSize: "0.85rem", lineHeight: `${BAR}px`, color: "text.secondary", fontVariantNumeric: "tabular-nums"}}>
                    {rugnuxDetail}
                </Typography>
            </Box>

            {/* the kinds of step, each with its time */}
            {kinds.length > 0 &&
                <Box sx={{gridColumn: {xs: "1 / 3", lg: "2 / 4"}, display: "flex", flexWrap: "wrap", gap: 0.75, mt: 0.25}}>
                    {kinds.map((k, i) => (
                        <Tooltip key={i} arrow title={k.titles.join(" · ")}>
                            <Box sx={{display: "inline-flex", alignItems: "center", gap: 0.75, px: 1, height: 22, borderRadius: "11px",
                                bgcolor: pal.track, fontSize: "0.75rem", whiteSpace: "nowrap",
                                ...(k.open && running && {animation: `${pulse} 1.6s ease-in-out infinite`,
                                    "@media (prefers-reduced-motion: reduce)": {animation: "none"}})}}>
                                <Box sx={{width: 8, height: 8, borderRadius: "2px", bgcolor: colours[k.tag]}}/>
                                <Box component="span" sx={{fontWeight: 700}}>{k.tag}</Box>
                                <Box component="span" sx={{color: "text.secondary", fontVariantNumeric: "tabular-nums"}}>
                                    {k.open && running && i === kinds.length - 1 && s.step_progress !== undefined
                                        ? `${(100 * s.step_progress).toFixed(0)} %` : seconds(k.seconds)}
                                </Box>
                            </Box>
                        </Tooltip>
                    ))}
                </Box>}
        </Box>
    );
}

export default RugnuxProgress;
