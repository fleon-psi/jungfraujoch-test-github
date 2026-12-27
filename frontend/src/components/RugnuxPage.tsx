/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {Alert, Box, Button, Collapse, Paper, Stack, Tooltip, Typography, useMediaQuery, useTheme} from "@mui/material";
import {keyframes} from "@mui/system";
import {useQuery, useQueryClient} from "@tanstack/react-query";
import {
    getConfigRugnuxOptions, getRugnuxStatusOptions, getRugnuxStatusQueryKey, postRugnuxClearMutation
} from "../client/@tanstack/react-query.gen";
import {rugnux_live_status} from "../client";
import {useTokenRequired} from "../auth";
import {LivePalette, livePalette} from "../livePalette";
import EmptyState from "./EmptyState";
import {UploadSnackbarView} from "./SettingsPanel";
import {useUpload} from "./useUpload";
import RugnuxTriage from "./RugnuxTriage";
import RugnuxTimeline from "./RugnuxTimeline";
import RugnuxSettings from "./RugnuxSettings";
import RugnuxHero from "./RugnuxHero";
import RugnuxStills from "./RugnuxStills";
import RugnuxShellPlots from "./RugnuxShellPlots";
import RugnuxProgress from "./RugnuxProgress";
import RugnuxImage from "./RugnuxImage";
import RugnuxCollectionPlots from "./RugnuxCollectionPlots";
import {BlobTable, lastImageTime, ModelScores, StepTable, VerdictAlert} from "./RugnuxParts";
import BoltIcon from "@mui/icons-material/Bolt";
import ExpandMoreIcon from "@mui/icons-material/ExpandMore";
import ClearAllIcon from "@mui/icons-material/ClearAll";
import {lazy, Suspense, useEffect, useRef, useState} from "react";

// The live page as one control-room screen, in the app's own light or dark: on a wide window a stage the height
// of the window, edged in the colour of the run's phase, that shows everything at once - images, structure,
// statistics; in a narrower one the same pieces flow down the page (FlowDashboard).
// Across the top, the phase, the two progress bars (the detector's and rugnux's) and the clock the run is
// judged by. Below, left to right: the hero numbers of the merge as a rail, the diffraction image the broker
// is on, the placed model in Mol* (the run's step until there is one), and the triage badges over the merge by
// resolution shell - completeness and CC1/2, small and square. Under the image and the model, the collection
// image by image: spots and background, and the per-image scale with the frames the merge left out. Everything
// else - the timeline, step notes,
// summary rows, warnings, the serial pre-pass geometry - sits under a "Details" fold below the stage, and the
// settings under that.

// Mol* is large: loaded only when there is a model to show.
const RugnuxStructureViewer = lazy(() => import("./RugnuxStructureViewer"));

const pulse = keyframes`
    0%, 100% { opacity: 1; }
    50% { opacity: .45; }
`;

const LABEL_SX = {fontSize: "0.7rem", fontWeight: 700, letterSpacing: ".1em", textTransform: "uppercase" as const,
    color: "text.secondary", whiteSpace: "nowrap" as const, overflow: "hidden", textOverflow: "ellipsis"};

// What the run is doing, in one word, with the colour the rest of the screen takes from it.
function phase(s: rugnux_live_status, pal: LivePalette): { label: string, colour: string } {
    if (s.state === "Running")
        return lastImageTime(s) === undefined
            ? {label: "Collecting", colour: pal.collecting} : {label: "Processing", colour: pal.processing};
    if (s.state === "Done")
        return s.verdict === "OK" || !s.verdict ? {label: "Done", colour: pal.ok}
            : s.verdict === "WARNINGS" ? {label: "Done", colour: pal.attention}
                : {label: `Done · ${s.verdict.toLowerCase()}`, colour: pal.serious};
    if (s.state === "Failed")
        return {label: "Failed", colour: pal.serious};
    return {label: s.state, colour: "text.disabled"};
}

// Back to the empty page, as if nothing was measured: the broker forgets the run's result (POST /rugnux/clear).
// Offered once the run is over; the images and the collection's plots elsewhere are kept.
function ClearButton() {
    const queryClient = useQueryClient();
    const clear = useUpload({...postRugnuxClearMutation(),
        onSuccess: () => queryClient.invalidateQueries({queryKey: getRugnuxStatusQueryKey()})});
    return (
        <>
            <Button size="small" variant="outlined" color="inherit" startIcon={<ClearAllIcon/>}
                    disabled={clear.pending} onClick={() => clear.submit(undefined)}
                    sx={{ml: "auto !important", flexShrink: 0, height: 30, color: "text.secondary"}}>
                Clear
            </Button>
            <UploadSnackbarView snackbar={clear.snackbar}/>
        </>
    );
}

// Phase, the dataset, the progress block and the clock: the number the run is judged by - seconds since the first
// image while it runs, from the last image to all results written once it is over. The line of the phase keeps
// its height whatever comes on it (the Clear button), so nothing under it moves at the end. What the run found
// wrong is not here: the checks on the side say it.
function Header({s, name, deadline_s, measuring, pal}:
                    { s: rugnux_live_status, name?: string, deadline_s: number, measuring: boolean, pal: LivePalette }) {
    const p = phase(s, pal);
    const running = s.state === "Running";
    const lastImage = lastImageTime(s);
    const latency = s.last_image_to_written_s;
    const clock = latency !== undefined
        ? {caption: "last image → written", value: latency, colour: p.colour}
        : lastImage !== undefined
            ? {caption: "since last image", value: s.elapsed_s - lastImage, colour: pal.processing}
            : {caption: "since first image", value: s.elapsed_s, colour: "text.primary"};
    const deadline = running && lastImage !== undefined && deadline_s > 0 ? lastImage + deadline_s - s.elapsed_s : undefined;

    return (
        <Box sx={{display: "grid", gridTemplateColumns: {xs: "1fr", md: "minmax(0, 1fr) auto"}, gap: 4, alignItems: "center"}}>
            <Box sx={{minWidth: 0}}>
                <Stack direction="row" spacing={2} alignItems="center" sx={{minWidth: 0, height: 32, mb: 1.5}}>
                    <Typography sx={{fontSize: "1.5rem", fontWeight: 900, letterSpacing: ".08em", textTransform: "uppercase",
                        color: p.colour, whiteSpace: "nowrap", lineHeight: 1, ...(running && {animation: `${pulse} 2.4s ease-in-out infinite`,
                            "@media (prefers-reduced-motion: reduce)": {animation: "none"}})}}>
                        {p.label}
                    </Typography>
                    {name && <Tooltip arrow title={`File prefix: ${name}`}>
                        <Typography noWrap sx={{fontSize: "1.25rem", fontWeight: 700, minWidth: 0, flexShrink: 0, maxWidth: "40%"}}>
                            {name.split("/").pop()}
                        </Typography>
                    </Tooltip>}
                    {!running && !measuring && <ClearButton/>}
                </Stack>
                <RugnuxProgress s={s} deadline_s={deadline_s}/>
            </Box>
            <Box sx={{textAlign: "right", minWidth: 220}}>
                <Typography sx={LABEL_SX}>{clock.caption}</Typography>
                <Typography sx={{fontSize: "3.6rem", lineHeight: 1, fontWeight: 900, color: clock.colour, fontVariantNumeric: "tabular-nums"}}>
                    {clock.value.toFixed(1)}<Box component="span" sx={{fontSize: "1.4rem", ml: 0.5, color: "text.secondary"}}>s</Box>
                </Typography>
                <Typography sx={{fontSize: "0.8rem", color: deadline !== undefined && deadline < 10 ? pal.attention : "text.secondary", minHeight: "1.3em"}}>
                    {deadline !== undefined ? `deadline in ${Math.max(0, deadline).toFixed(0)} s` : ""}
                </Typography>
            </Box>
        </Box>
    );
}

function Later({text}: { text: string }) {
    return <Typography sx={{color: "text.disabled", m: "auto", textAlign: "center", px: 2}}>{text}</Typography>;
}

// The step rugnux is on, large with its progress and what it has noted so far, filling the centre until there
// is a model to show; the steps behind it are on the strip under the bars.
function RunConsole({s, pal}: { s: rugnux_live_status, pal: LivePalette }) {
    const running = s.state === "Running";
    const current = running && s.steps.length > 0 && s.steps[s.steps.length - 1].duration_s === undefined
        ? s.steps[s.steps.length - 1] : undefined;
    if (!current)
        return <Later text={running ? "waiting for images" : s.state === "Failed" ? "failed" : "no model"}/>;
    return (
        <Box sx={{py: 2}}>
            <Typography sx={{fontSize: "2rem", fontWeight: 800, lineHeight: 1.1, animation: `${pulse} 2.4s ease-in-out infinite`,
                "@media (prefers-reduced-motion: reduce)": {animation: "none"}}}>
                {current.title}{s.step_progress !== undefined && <Box component="span" sx={{color: pal.processing, ml: 2}}>{(100 * s.step_progress).toFixed(0)} %</Box>}
            </Typography>
            {current.notes.map((note, i) => <Typography key={i} sx={{color: "text.secondary", mt: i === 0 ? 1.5 : 0.5}}>{note}</Typography>)}
        </Box>
    );
}

// One division of the stage: a small-caps label, then its content filling the rest
function Division({label, children, sx}: { label?: React.ReactNode, children: React.ReactNode, sx?: object }) {
    return (
        <Box sx={{display: "flex", flexDirection: "column", minHeight: 0, minWidth: 0, ...sx}}>
            {label && <Typography sx={{...LABEL_SX, mb: 1}}>{label}</Typography>}
            {children}
        </Box>
    );
}

// The model shows once a rotation run is over; serial data place it on each provisional merge
const modelShown = (s: rugnux_live_status) => s.model !== undefined && s.placed_model && (s.state !== "Running" || s.stills !== undefined);

function Centre({s, pal}: { s: rugnux_live_status, pal: LivePalette }) {
    const m = s.model;
    // The viewer reloads when the model step has a new result, not every time the status is polled.
    if (m && modelShown(s)) {
        const resultKey = s.stills
            ? `${m.placement} ${m.r_work} ${m.r_free} ${m.refinement?.r_free} ${s.refined_model}`
            : `${s.elapsed_s}`;
        return (
            <Division sx={{flexGrow: 1}} label={s.refined_model ? "Model · refined" : "Model · placed"}>
                <Box sx={{flexGrow: 1, minHeight: 0}}>
                    <Suspense fallback={<Later text="Loading viewer..."/>}>
                        <RugnuxStructureViewer resultKey={resultKey} anomalous={s.anomalous_map} fill peaks={m.refinement?.blobs}
                                               anomalousSignal={s.anomalous_signal}/>
                    </Suspense>
                </Box>
            </Division>
        );
    }
    return <Division sx={{flexGrow: 1}} label="Run"><RunConsole s={s} pal={pal}/></Division>;
}

// Size of an element in px, kept up to date as the page resizes: the plots need theirs in pixels.
function useSize() {
    const ref = useRef<HTMLDivElement>(null);
    const [size, setSize] = useState({width: 0, height: 0});
    useEffect(() => {
        if (!ref.current)
            return;
        const observer = new ResizeObserver(entries => setSize({width: entries[0].contentRect.width, height: entries[0].contentRect.height}));
        observer.observe(ref.current);
        return () => observer.disconnect();
    }, []);
    return [ref, size.width, size.height] as const;
}

// The checks: what the pathology checklist made of the merge, a failed run's message, or what is still to come
function Checks({s, pal}: { s: rugnux_live_status, pal: LivePalette }) {
    if (s.triage && s.triage.length > 0)
        return <RugnuxTriage items={s.triage}/>;
    if (s.state === "Failed")
        return <Typography sx={{color: pal.serious, fontWeight: 600}}>{s.message}</Typography>;
    return <Later text={s.stills ? "checks after the first merge" : "checks after the run"}/>;
}

// row: the two plots side by side; else one above the other
function ShellPlotsOrLater({s, height, row}: { s: rugnux_live_status, height: number, row?: boolean }) {
    if (!s.shells || s.shells.length === 0)
        return <Later text={s.stills ? "after the first merge" : "after scaling"}/>;
    return <RugnuxShellPlots shells={s.shells} d_min={s.overall?.d_min ?? s.d_min} fit={s.resolution_fit} row={row} height={height}/>;
}

// The right panel: the checks, and under them the shell plots, small and square, one above the other
// (side: their side in px; sx: how the plots' division takes its height - on the stage, what the checks leave)
function RightPanel({s, pal, side, sx, plotsRef}: { s: rugnux_live_status, pal: LivePalette, side: number, sx?: object,
    plotsRef?: React.Ref<HTMLDivElement> }) {
    return (
        <>
            <Box sx={{flex: "0 1 auto", maxHeight: "40%", overflowY: "auto", display: "flex", "& > *": {flexShrink: 0}}}>
                <Checks s={s} pal={pal}/>
            </Box>
            <Division label={<>By resolution{s.stills && s.shells_merge && ` · ${s.shells_merge}`}</>} sx={sx}>
                <Box ref={plotsRef} sx={{display: "flex", flexGrow: 1, minHeight: 0}}>
                    <Box sx={{width: side, maxWidth: "100%"}}><ShellPlotsOrLater s={s} height={side}/></Box>
                </Box>
            </Division>
        </>
    );
}

type DashboardProps = { s: rugnux_live_status, name?: string, givenCell?: string, deadline_s: number, modelLoaded: boolean,
    measuring: boolean, pal: LivePalette };

// Spots and predictions are drawn on an image only where the broker analysed it: a serial run's images after
// the pre-pass. A rotation run's images are analysed by rugnux's own passes and carry neither.
const overlaysOn = (s: rugnux_live_status) => s.stills !== undefined && s.stills.images_analysed > 0;

// The height of the collection strip along the bottom and the width of the rail and the right panel, from the
// window so the stage holds everything without scrolling: the image and the model take what is left.
const STRIP = "clamp(150px, 14vh, 260px)";
const RAIL = "clamp(200px, 12vw, 420px)";
const RIGHT = "clamp(220px, 15vw, 360px)";
const AXIS_TITLE = 18;   // what the lower of two stacked shell plots adds for the axis title (RugnuxShellPlots)

// The stage of a wide window (xl): the height of the window, nothing scrolls.
function StageDashboard({s, name, givenCell, deadline_s, modelLoaded, measuring, pal}: DashboardProps) {
    const [stripRef, , stripHeight] = useSize();
    const [imageRef, , imageHeight] = useSize();
    const [rightRef, rightWidth] = useSize();
    const [plotsRef, , plotsHeight] = useSize();
    // the shell plots, square, one above the other in the right panel: as large as its width or the height the
    // checks leave them allows
    const side = Math.max(120, Math.min(rightWidth, (plotsHeight - AXIS_TITLE) / 2));
    const hairline = {borderLeft: "1px solid", borderColor: "divider", pl: 2.5};
    return (
        <Box sx={{display: "grid", gridTemplateRows: "auto minmax(0, 1fr)", gap: 2.5, height: "100%", minHeight: 0}}>
            <Header s={s} name={name} deadline_s={deadline_s} measuring={measuring} pal={pal}/>
            <Box sx={{display: "grid", gap: 2.5, minHeight: 0, gridTemplateColumns: `${RAIL} auto minmax(0, 1fr) ${RIGHT}`,
                gridTemplateRows: `minmax(0, 1fr) ${STRIP}`}}>
                <Division label="Merge" sx={{gridColumn: 1, gridRow: "1 / 3"}}>
                    <RugnuxHero s={s} modelLoaded={modelLoaded} givenCell={givenCell} column/>
                </Division>
                {/* the image, square with the row's height, in a column of its own width; the model takes the rest */}
                <Division label="Image" sx={{...hairline, gridColumn: 2, gridRow: 1}}>
                    <Box ref={imageRef} sx={{flexGrow: 1, minHeight: 0}}>
                        <Box sx={{width: `${imageHeight}px`}}>
                            <RugnuxImage measuring={measuring} overlays={overlaysOn(s)}/>
                        </Box>
                    </Box>
                </Division>
                <Box sx={{...hairline, gridColumn: 3, gridRow: 1, minHeight: 0, display: "flex", flexDirection: "column"}}>
                    <Centre s={s} pal={pal}/>
                </Box>
                {/* the checks over the shell plots, small and square - a point a shell */}
                <Box ref={rightRef} sx={{...hairline, gridColumn: 4, gridRow: "1 / 3", minHeight: 0, display: "flex", flexDirection: "column", gap: 2.5}}>
                    <RightPanel s={s} pal={pal} side={side} sx={{flex: "1 1 0", minHeight: 0}} plotsRef={plotsRef}/>
                </Box>
                {/* the collection image by image along the bottom, wide - a point an image */}
                <Division label="Collection" sx={{...hairline, gridColumn: "2 / 4", gridRow: 2, minHeight: 0}}>
                    <Box ref={stripRef} sx={{flexGrow: 1, minHeight: 0}}>
                        <RugnuxCollectionPlots s={s} height={Math.max(130, stripHeight)}/>
                    </Box>
                </Division>
            </Box>
        </Box>
    );
}

// The side of the square shell plots, the height of the collection strip and the width of the right panel,
// below the stage
const FLOW_SQUARE = 240;
const FLOW_STRIP = 200;
const FLOW_RIGHT = 220;

// A narrower window (the common case: a browser beside other windows), where the page scrolls: the merge's
// numbers as a row of tiles under the header, then the image and the model side by side, as large as the width
// allows - one above the other where that would leave them under 360 px - with the right panel (the checks over
// the shell plots, small and square) beside them from 1200 px, then the collection plots, wide. Narrower than
// that, the shell plots come after the collection, with the checks beside them.
function FlowDashboard({s, name, givenCell, deadline_s, modelLoaded, measuring, pal}: DashboardProps) {
    const twoUp = useMediaQuery("(min-width: 1000px)");
    const wide = useMediaQuery("(min-width: 1200px)");
    return (
        <Stack spacing={2.5}>
            <Header s={s} name={name} deadline_s={deadline_s} measuring={measuring} pal={pal}/>
            <Division label="Merge"><RugnuxHero s={s} modelLoaded={modelLoaded} givenCell={givenCell}/></Division>
            <Box sx={{display: "grid", gap: 2.5, alignItems: "stretch",
                gridTemplateColumns: wide ? `1fr 1fr ${FLOW_RIGHT}px` : twoUp ? "1fr 1fr" : "1fr"}}>
                <Division label="Image"><RugnuxImage measuring={measuring} overlays={overlaysOn(s)}/></Division>
                {/* beside the image the model is as tall as the image; under it, as tall as Mol* needs */}
                <Box sx={{display: "flex", flexDirection: "column", minHeight: twoUp ? 0 : modelShown(s) ? 480 : 0}}>
                    <Centre s={s} pal={pal}/>
                </Box>
                {/* the row grows to the panel where it is taller than the image: the model fills it */}
                {wide && <Box sx={{display: "flex", flexDirection: "column", gap: 2.5}}>
                    <RightPanel s={s} pal={pal} side={FLOW_RIGHT}/>
                </Box>}
            </Box>
            <Division label="Collection"><RugnuxCollectionPlots s={s} height={FLOW_STRIP}/></Division>
            {!wide && <Box sx={{display: "grid", gap: 2.5, gridTemplateColumns: twoUp ? "auto minmax(0, 1fr)" : "1fr", alignItems: "start"}}>
                <Division label={<>By resolution{s.stills && s.shells_merge && ` · ${s.shells_merge}`}</>}
                          sx={{width: 2 * FLOW_SQUARE + 12, maxWidth: "100%", minHeight: {xs: 120, sm: FLOW_SQUARE}}}>
                    <Box sx={{display: "flex", flexGrow: 1, "& > *": {width: "100%"}}}><ShellPlotsOrLater s={s} height={FLOW_SQUARE} row/></Box>
                </Division>
                <Division label="Checks" sx={{minHeight: 120}}>
                    <Box sx={{display: "flex", flexGrow: 1}}><Checks s={s} pal={pal}/></Box>
                </Division>
            </Box>}
        </Stack>
    );
}

function Dashboard(props: DashboardProps) {
    const stage = useMediaQuery(useTheme().breakpoints.up("xl"));
    return stage ? <StageDashboard {...props}/> : <FlowDashboard {...props}/>;
}

// What the stage leaves out, below it: the timeline, the steps with their notes, the summary rows
// and warnings, the model's scores, and the serial pre-pass geometry.
function Details({s, deadline_s}: { s: rugnux_live_status, deadline_s: number }) {
    const [open, setOpen] = useState(false);
    const mrSeconds = s.steps.find(step => step.title === "Molecular replacement")?.duration_s;
    return (
        <Paper sx={{p: 2}}>
            <Button onClick={() => setOpen(o => !o)} size="large"
                    endIcon={<ExpandMoreIcon sx={{transform: open ? "rotate(180deg)" : "none", transition: "transform 200ms"}}/>}>
                Details - timeline, steps, result rows{s.warnings.length > 0 && `, ${s.warnings.length} warning${s.warnings.length > 1 ? "s" : ""}`}
            </Button>
            <Collapse in={open} unmountOnExit>
                <Stack spacing={3} sx={{mt: 2}}>
                    <VerdictAlert s={s}/>
                    {s.probe && <Alert severity={s.probe.startsWith("no lattice") ? "warning" : "info"}>
                        Lattice probe{s.probe_s !== undefined && ` at ${s.probe_s.toFixed(1)} s`}: {s.probe}</Alert>}
                    <RugnuxTimeline s={s} deadline_s={deadline_s}/>
                    {s.stills && <RugnuxStills st={s.stills}/>}
                    {s.model && <ModelScores m={s.model} mrSeconds={mrSeconds} anomalousSignal={s.anomalous_signal}/>}
                    {s.model?.refinement && <BlobTable blobs={s.model.refinement.blobs} anomalousSignal={s.anomalous_signal}/>}
                    <Box sx={{display: "grid", gridTemplateColumns: {xs: "1fr", lg: "1fr 1fr"}, gap: 3, alignItems: "start"}}>
                        <StepTable steps={s.steps}/>
                        <Stack spacing={2}>
                            {s.summary.length > 0 &&
                                <Box component="table" sx={{borderCollapse: "collapse", "& td": {py: 0.5, pr: 2, verticalAlign: "top"},
                                    "& td:first-of-type": {fontWeight: 600, whiteSpace: "nowrap"}}}>
                                    <tbody>{s.summary.map((row, i) => <tr key={i}><td>{row.label}</td><td>{row.value}</td></tr>)}</tbody>
                                </Box>}
                            {s.warnings.map((w, i) => <Alert key={i} severity="warning">{w}</Alert>)}
                        </Stack>
                    </Box>
                </Stack>
            </Collapse>
        </Paper>
    );
}

// name: the file prefix of the collection; givenCell: the unit cell it was started with, if any
function RugnuxPage({measuring, name, givenCell}: { measuring: boolean, name?: string, givenCell?: string }) {
    const {data: settings} = useQuery({...getConfigRugnuxOptions(), refetchInterval: 2000});
    const enabled = settings?.enable === true;
    const {data: s, isError} = useQuery({
        ...getRugnuxStatusOptions(),
        refetchInterval: 1000,
        enabled,
    });
    const tokenRequired = useTokenRequired();
    const pal = livePalette(useTheme().palette.mode);

    let empty;
    if (settings !== undefined && !enabled)
        empty = "Rugnux live mode is off - enable it below";
    else if (isError && tokenRequired)
        empty = "Dataset token required (key button in the top bar)";
    else if (isError || s === undefined || s.state === 'Idle')
        empty = "No rugnux run yet - start a collection with live processing enabled";

    // The stage is the height of the window less the app's bars, so the essentials never scroll on a desktop
    // screen; below the xl breakpoint it flows.
    return (
        <Stack spacing={2}>
            <Paper sx={{p: 2.5, pt: 2, borderTop: "4px solid", borderColor: s && !empty ? phase(s, pal).colour : "divider",
                height: {xl: "calc(100vh - 196px)"}, minHeight: {xl: 720}, overflow: "hidden"}}>
                {empty || !s
                    ? <Box sx={{height: "100%", display: "flex", "& .MuiSvgIcon-root, & p": {color: "text.secondary"}}}>
                        <Box sx={{m: "auto"}}><EmptyState icon={<BoltIcon fontSize="inherit"/>} text={empty ?? ""}/></Box>
                      </Box>
                    : <Dashboard s={s} name={name} givenCell={givenCell} deadline_s={settings?.deadline_s ?? 0} modelLoaded={settings?.model_loaded === true}
                                 measuring={measuring} pal={pal}/>}
            </Paper>
            {s && !empty && <Details s={s} deadline_s={settings?.deadline_s ?? 0}/>}
            <RugnuxSettings measuring={measuring}/>
        </Stack>
    );
}

export default RugnuxPage;
