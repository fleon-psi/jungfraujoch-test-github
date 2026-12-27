/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {Alert, AlertTitle, Box, Chip, Paper, Table, TableBody, TableCell, TableContainer, TableHead, TableRow, Typography} from "@mui/material";
import {indigo, lime, deepOrange, grey} from "@mui/material/colors";
import {alpha, SxProps, Theme} from "@mui/material/styles";
import {rugnux_live_blob, rugnux_live_model, rugnux_live_status, rugnux_live_step} from "../client";

// Pieces of the rugnux live status shared by the dashboard card and the Rugnux page.

export const verdictSeverity = (verdict: string) => {
    switch (verdict) {
        case "OK":
            return "success";
        case "WARNINGS":
            return "warning";
        case "CANCELLED":
            return "info";
        default:
            return "error";
    }
};

// When the last image arrived, in seconds since the first image. Older brokers do not report
// it; there it follows from the latency (every result written `latency` after the last image).
export const lastImageTime = (s: rugnux_live_status) =>
    s.last_image_s ?? (s.last_image_to_written_s !== undefined ? s.elapsed_s - s.last_image_to_written_s : undefined);

const STATE_COLOUR: Record<string, { bg: string, fg: string }> = {
    Running: {bg: indigo[500], fg: "#fff"},
    Done: {bg: lime[600], fg: "rgba(0,0,0,.87)"},
    Failed: {bg: deepOrange[700], fg: "#fff"},
    Cancelled: {bg: grey[500], fg: "#fff"},
    Skipped: {bg: grey[400], fg: "rgba(0,0,0,.87)"},
};

export function StateChip({state, large}: { state: string, large?: boolean }) {
    const colour = STATE_COLOUR[state] ?? STATE_COLOUR.Skipped;
    return <Chip label={state} sx={{bgcolor: colour.bg, color: colour.fg, fontWeight: 700,
        ...(large && {fontSize: "1rem", height: 34, px: 1})}}/>;
}

// Why the run failed (or what it reports), as rugnux words it.
export function RunMessage({s, sx}: { s: rugnux_live_status, sx?: SxProps<Theme> }) {
    if (!s.message)
        return null;
    return (
        <Alert severity={s.state === 'Failed' ? "error" : "info"} sx={[{width: "100%", textAlign: "left"}, ...(Array.isArray(sx) ? sx : [sx])]}>
            {s.message}
        </Alert>
    );
}

export function CutAlert({s}: { s: rugnux_live_status }) {
    if (!s.cut)
        return null;
    return (
        <Alert severity="warning" variant="filled" sx={{width: "100%", textAlign: "left", fontSize: "1.05rem"}}>
            Analysis cut ({s.cut}){s.cut_s !== undefined && ` at ${s.cut_s.toFixed(1)} s`} - results as established
        </Alert>
    );
}

export function ProbeAlert({s, large}: { s: rugnux_live_status, large?: boolean }) {
    if (!s.probe)
        return null;
    const noLattice = s.probe.startsWith("no lattice");
    return (
        <Alert severity={noLattice ? "warning" : "info"} variant={large ? "filled" : "standard"}
               sx={{width: "100%", textAlign: "left", ...(large && {fontSize: "1.15rem", alignItems: "center"})}}>
            {large && <AlertTitle sx={{mb: 0, fontSize: "0.8rem", textTransform: "uppercase", letterSpacing: ".06em"}}>
                Lattice probe{s.probe_s !== undefined && ` · ${s.probe_s.toFixed(1)} s after the first image`}
            </AlertTitle>}
            {s.probe}{!large && s.probe_s !== undefined && ` (at ${s.probe_s.toFixed(1)} s)`}
        </Alert>
    );
}

export function VerdictAlert({s}: { s: rugnux_live_status }) {
    if (!s.verdict)
        return null;
    return (
        <Alert severity={verdictSeverity(s.verdict)} sx={{width: "100%", textAlign: "left"}}>
            <AlertTitle sx={{fontWeight: 700}}>{s.verdict}</AlertTitle>
            {s.verdict_text}
        </Alert>
    );
}

const stepDuration = (step: rugnux_live_step) =>
    step.duration_s !== undefined ? step.duration_s.toFixed(1) + " s" : "running";

export function StepTable({steps}: { steps: rugnux_live_step[] }) {
    if (steps.length === 0)
        return null;
    return (
        <TableContainer component={Paper} variant="outlined">
            <Table size="small">
                <TableBody>
                    {steps.map((step, i) => (
                        <TableRow key={i} sx={step.duration_s === undefined ? {bgcolor: "action.hover"} : undefined}>
                            <TableCell sx={{verticalAlign: "top", color: "text.secondary", width: 72, whiteSpace: "nowrap"}}>
                                {step.started_s.toFixed(1)} s
                            </TableCell>
                            <TableCell sx={{verticalAlign: "top"}}>
                                <Typography variant="body2" sx={{fontWeight: 600}}>{step.title}</Typography>
                                {step.notes.map((note, j) =>
                                    <Box key={j} sx={{color: "text.secondary", fontSize: "0.85rem"}}>{note}</Box>)}
                            </TableCell>
                            <TableCell align="right" sx={{verticalAlign: "top", whiteSpace: "nowrap",
                                fontWeight: step.duration_s === undefined ? 700 : 400}}>
                                {stepDuration(step)}
                            </TableCell>
                        </TableRow>
                    ))}
                </TableBody>
            </Table>
        </TableContainer>
    );
}

function ScoreTile({label, value, sub, accent}: { label: string, value: string, sub?: string, accent?: boolean }) {
    return (
        <Box sx={{p: 1.5, borderRadius: 2, border: "1px solid", minWidth: 0,
            bgcolor: t => accent ? alpha(t.palette.primary.main, 0.08) : "action.hover",
            borderColor: t => accent ? alpha(t.palette.primary.main, 0.2) : "divider"}}>
            <Typography sx={{fontSize: "0.72rem", fontWeight: 700, letterSpacing: ".06em", textTransform: "uppercase",
                color: accent ? "primary.main" : "text.secondary", whiteSpace: "nowrap"}}>{label}</Typography>
            <Typography sx={{fontSize: "1.6rem", lineHeight: 1.2, fontWeight: 700, color: "primary.main",
                fontVariantNumeric: "tabular-nums", whiteSpace: "nowrap", overflow: "hidden", textOverflow: "ellipsis"}}>
                {value}</Typography>
            {sub && <Typography sx={{fontSize: "0.8rem", color: "text.secondary"}}>{sub}</Typography>}
        </Box>
    );
}

const PLACEMENT: Record<string, string> = {MR: "MR", RIGID_BODY: "Rigid body", NOT_PLACED: "Not placed"};

// What the run made of the model, in the numbers of the report's MODEL VALIDATION section; mrSeconds is how long
// the molecular-replacement step took. Nothing is refined, so the R-factors are those of the model as placed.
// The strongest anomalous peak is shown only where the data carry anomalous signal: without it, it is noise.
export function ModelScores({m, mrSeconds, anomalousSignal}:
                                { m: rugnux_live_model, mrSeconds?: number, anomalousSignal: boolean }) {
    const tiles: { label: string, value: string, sub?: string, accent?: boolean }[] = [];
    let placedSub = m.reason || m.mr_decision;
    if (m.placement === "MR" && m.copies != null)
        placedSub = `${m.copies} ${m.copies === 1 ? "copy" : "copies"} in ${m.mr_space_group}`
            + (mrSeconds !== undefined ? `, found in ${mrSeconds.toFixed(1)} s` : "");
    else if (m.placement === "RIGID_BODY")
        placedSub = m.rigid_body_shift_A != null
            ? `moved ${m.rigid_body_angle_deg?.toFixed(1)}° and ${m.rigid_body_shift_A.toFixed(2)} Å`
            : "fits where it is";
    tiles.push({label: "Placement", value: PLACEMENT[m.placement] ?? m.placement, sub: placedSub,
        accent: m.placement !== "NOT_PLACED"});
    if (m.tf_z != null)
        tiles.push({label: "TFZ", value: m.tf_z.toFixed(1),
            sub: [m.rf_z != null && `RFZ ${m.rf_z.toFixed(1)}`, m.llg_z != null && `LLG-Z ${m.llg_z.toFixed(1)}`,
                m.mr_d_min != null && `search to ${m.mr_d_min.toFixed(1)} Å`].filter(Boolean).join(" · ")});
    if (m.r_free != null)
        tiles.push({label: "R-free", value: m.r_free.toFixed(3), accent: true,
            sub: `R-work ${m.r_work?.toFixed(3)} · model as placed, unrefined`});
    if (m.cc_model != null)
        tiles.push({label: "CC (model, data)", value: m.cc_model.toFixed(2), sub: "intensities, all reflections"});
    if (m.fit_sigma != null)
        tiles.push({label: "Fit over random", value: `${m.fit_sigma >= 0 ? "+" : ""}${m.fit_sigma.toFixed(1)} σ`,
            sub: "R-work against the model in random orientations"});
    if (m.map_atom_sigma != null)
        tiles.push({label: "2Fo−Fc at atoms", value: `${m.map_atom_sigma.toFixed(1)} σ`, sub: "mean at the atom centres"});
    if (anomalousSignal && m.anomalous_site && m.anomalous_site_sigma != null)
        tiles.push({label: "Anomalous peak", value: `${m.anomalous_site_sigma.toFixed(1)} σ`, sub: m.anomalous_site});
    const rf = m.refinement;
    if (rf && rf.performed && rf.r_free != null)
        tiles.push({label: "R-free, refined", value: rf.r_free.toFixed(3), accent: true,
            sub: [`R-work ${rf.r_work?.toFixed(3)}`, rf.rmsd_bonds_A != null && `bonds ${rf.rmsd_bonds_A.toFixed(3)} Å`,
                `${rf.seconds.toFixed(1)} s on ${rf.on_gpu ? "GPU" : "CPU"}`, rf.cancelled && "cut short"]
                .filter(Boolean).join(" · ")});
    else if (rf)
        tiles.push({label: "Refinement", value: "failed", sub: rf.reason});
    if (rf && rf.waters_added != null)
        tiles.push({label: "Waters built", value: `+${rf.waters_added}`,
            sub: `${rf.waters_removed ?? 0} of the model's taken out · solvent refined`});
    if (rf && rf.performed) {
        const count = (kind: string) => rf.blobs.filter(b => b.kind === kind).length;
        const kinds = ([["LIGAND", "ligand"], ["WATER", "water"], ["ION", "ion"], ["MODEL_ERROR", "model error"]] as const)
            .map(([k, label]) => count(k) > 0 && `${count(k)} ${label}`).filter(Boolean).join(" · ");
        tiles.push({label: "Unexplained blobs", value: String(rf.blob_count),
            sub: (rf.blob_count > rf.blobs.length ? `strongest ${rf.blobs.length}: ` : "") + (kinds || "mFo−DFc above 4 σ")});
    }
    return (
        <Box sx={{display: "grid", gap: 1.5, gridTemplateColumns: "repeat(auto-fit, minmax(190px, 1fr))"}}>
            {tiles.map(t => <ScoreTile key={t.label} {...t}/>)}
        </Box>
    );
}

const BLOB_KIND: Record<rugnux_live_blob["kind"], string> = {
    ION: "ion", WATER: "water", LIGAND: "ligand", MODEL_ERROR: "model error", UNASSIGNED: "unassigned"};

// The refined model's unexplained blobs, strongest first. The anomalous map's peak at each is shown only where the
// data carry anomalous signal: without it, it is noise.
export function BlobTable({blobs, anomalousSignal}: { blobs: rugnux_live_blob[], anomalousSignal: boolean }) {
    if (blobs.length === 0)
        return null;
    const anomalous = anomalousSignal && blobs.some(b => b.anomalous_sigma != null);
    return (
        <TableContainer component={Paper} variant="outlined" sx={{maxHeight: 400}}>
            <Table size="small" stickyHeader>
                <TableHead>
                    <TableRow>
                        <TableCell>Blob</TableCell>
                        <TableCell align="right">peak σ</TableCell>
                        <TableCell align="right">volume Å³</TableCell>
                        <TableCell>nearest atom</TableCell>
                        {anomalous && <TableCell align="right">anom σ</TableCell>}
                    </TableRow>
                </TableHead>
                <TableBody>
                    {blobs.map((b, i) => (
                        <TableRow key={i}>
                            <TableCell>{i + 1}. {BLOB_KIND[b.kind]}</TableCell>
                            <TableCell align="right">{b.peak_sigma.toFixed(1)}</TableCell>
                            <TableCell align="right">{b.volume_A3.toFixed(1)}</TableCell>
                            <TableCell>{b.nearest_atom_distance_A != null
                                ? `${b.nearest_atom} ${b.nearest_atom_distance_A.toFixed(1)} Å` : ""}</TableCell>
                            {anomalous && <TableCell align="right">{b.anomalous_sigma?.toFixed(1)}</TableCell>}
                        </TableRow>
                    ))}
                </TableBody>
            </Table>
        </TableContainer>
    );
}
