/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {Box, Tooltip, Typography} from "@mui/material";
import {keyframes} from "@mui/system";
import {rugnux_live_status} from "../client";

// The headline of a rugnux live run as big numbers with one-word captions, in the order a crystallographer
// reads a merge: how far, how clean, how complete, in what symmetry and cell, and whether the model fits. "—" until
// the merge the numbers are of exists (the scaling of a rotation run, each provisional merge of a serial one);
// the unit cell comes earlier, with the lattice probe.
// Everything explanatory is in the tooltips.

const fadeIn = keyframes`
    from { opacity: 0; transform: scale(.94); }
    to { opacity: 1; transform: none; }
`;

// The short Hermann-Mauguin symbol with screw axes subscripted and rotoinversions overlined, as the viewer
// writes it: "P 1 21 1" -> P2₁, "P 41 21 2" -> P4₁2₁2, "R 3 :H" -> H3.
export function SpaceGroup({hm}: { hm: string }) {
    const [symbol, setting] = hm.split(":").map(x => x.trim());
    let s = symbol;
    // the monoclinic shortening: "P 1 21 1" -> "P 21"
    const t = s.split(" ");
    if (t.length === 4 && t[1] === "1" && t[3] === "1")
        s = `${t[0]} ${t[2]}`;
    if (setting === "H")
        s = "H" + s.slice(1);
    return <>{s.split(" ").filter(x => x).map((token, i) => {
        if (token.length >= 2 && token[0] === "-")
            return <span key={i}><span style={{textDecoration: "overline"}}>{token[1]}</span>{token.slice(2)}</span>;
        if (token.length >= 2 && /\d/.test(token[0]) && /\d/.test(token[1]))
            return <span key={i}>{token[0]}<sub style={{fontSize: "0.6em", lineHeight: 0}}>{token[1]}</sub>{token.slice(2)}</span>;
        return <span key={i}>{token}</span>;
    })}</>;
}

type Tone = "plain" | "pending" | "good" | "bad";

const VALUE_COLOUR: Record<Tone, string> = {plain: "text.primary", pending: "text.disabled", good: "success.main", bad: "error.main"};

function Tile({value, caption, tip, tone}: { value: React.ReactNode, caption: string, tip: React.ReactNode, tone: Tone }) {
    return (
        <Tooltip title={tip} arrow placement="right">
            <Box sx={{px: 1.5, py: 0.25, minWidth: 0, borderLeft: "3px solid",
                borderColor: tone === "good" ? "success.main" : tone === "bad" ? "error.main" : "divider"}}>
                <Typography sx={{fontSize: "0.65rem", fontWeight: 700, letterSpacing: ".1em", textTransform: "uppercase",
                    color: "text.secondary", whiteSpace: "nowrap", lineHeight: 1.3}}>
                    {caption}
                </Typography>
                <Typography key={String(value)} component="div"
                            sx={{fontSize: "clamp(1.2rem, 1.3vw, 2.8rem)", lineHeight: 1.1, fontWeight: 800,
                                color: VALUE_COLOUR[tone], fontVariantNumeric: "tabular-nums", whiteSpace: "nowrap",
                                overflow: "hidden", textOverflow: "ellipsis", animation: `${fadeIn} 500ms ease-out`,
                                "@media (prefers-reduced-motion: reduce)": {animation: "none"}}}>
                    {value}
                </Typography>
            </Box>
        </Tooltip>
    );
}

// The whole-merge statistics: `overall` of the status (a shell row over the whole range) where the broker sends
// it; an older broker has them only as the words of the summary's Signal and Completeness rows ("I/sigma 35.2
// R_meas 4.8 %   CC1/2 1.000   ISa 30.2", "85.7 % over the full written range"), read back out of them here.
function summaryNumber(s: rugnux_live_status, row: RegExp, key: RegExp): number | undefined {
    const text = s.summary.find(r => row.test(r.label))?.value;
    const m = text?.match(key);
    return m ? parseFloat(m[1]) : undefined;
}

function overallStatistics(s: rugnux_live_status) {
    const o = s.overall;
    const pct = (x: number | undefined) => x === undefined ? undefined : 100 * x;
    return {
        d_min: o?.d_min ?? s.d_min,
        fit: s.resolution_fit,
        cc_half: o?.cc_half ?? summaryNumber(s, /^signal/i, /CC1\/2\s+([\d.]+)/),
        i_over_sigma: o?.i_over_sigma ?? summaryNumber(s, /^signal/i, /I\/sigma\s+([\d.]+)/),
        completeness: pct(o?.completeness) ?? summaryNumber(s, /^completeness/i, /([\d.]+)\s*%/),
        r_meas: pct(o?.r_meas) ?? summaryNumber(s, /^signal/i, /R_meas\s+([\d.]+)\s*%/),
        r_split: pct(o?.r_split) ?? summaryNumber(s, /^signal/i, /R_split\s+([\d.]+)\s*%/),
        multiplicity: o?.multiplicity,
    };
}

const FIT_TIP = "Fit over random: how far the placed model's R-work stands below that of the same model refitted "
    + "in random orientations, in standard deviations of those. It is the test rugnux places a model by. "
    + "Green: rugnux placed the model; red: it did not.";

// The unit cell as soon as there is one: the merge's (the summary's Unit cell row), else the lattice the run indexed,
// else the probe's on the first degrees - each a status line with the six numbers in it - else the one the
// collection was started with (a serial run's, which has no probe).
function unitCell(s: rugnux_live_status, givenCell?: string) {
    const six = (text?: string) => text?.match(/\d+(\.\d+)?([,\s]+\d+(\.\d+)?){5}/)?.[0].split(/[,\s]+/).map(parseFloat);
    const merged = six(s.summary.find(r => /^unit cell/i.test(r.label))?.value);
    if (merged)
        return {cell: merged, stage: "", source: "Unit cell of the merge."};
    const probe = six(s.probe);
    if (probe)
        return s.probe.startsWith("lattice on the sweep")
            ? {cell: probe, stage: " · indexed", source: "Unit cell of the lattice the run indexed; the merge's follows with scaling."}
            : {cell: probe, stage: " · probe", source: "Unit cell of the early lattice probe on the first degrees of the sweep: "
                    + "the reduced cell, preliminary."};
    const given = six(givenCell);
    if (given)
        return {cell: given, stage: " · given", source: "Unit cell the collection was started with."};
    return undefined;
}

function CellTile({s, givenCell}: { s: rugnux_live_status, givenCell?: string }) {
    const c = unitCell(s, givenCell);
    if (!c) {
        if (s.probe.startsWith("no lattice"))
            return <Tile value="none" caption="Unit cell" tone="bad" tip={s.probe}/>;
        return <Tile value="—" caption="Unit cell" tone="pending" tip="Comes with the lattice probe on the first degrees of the sweep."/>;
    }
    const len = (x: number) => x.toFixed(1);
    const ang = (x: number) => Number.isInteger(Math.round(x * 10) / 10) ? x.toFixed(0) : x.toFixed(1);
    return <Tile caption={`Unit cell${c.stage}`} tone="plain" tip={<>{s.probe && <>{s.probe}<br/><br/></>}{c.source}</>}
                 value={<>
                     <Box sx={{fontSize: "0.75em"}}>{c.cell.slice(0, 3).map(len).join(" ")}</Box>
                     <Box sx={{fontSize: "0.55em", fontWeight: 600, color: "text.secondary"}}>{c.cell.slice(3).map(ang).join(" ")} °</Box>
                 </>}/>;
}

// The model tile: green where rugnux placed the model, red where it did not, plain where there was none.
// Once refined, the refined R-free is the number. modelLoaded: a model is uploaded now.
function ModelTile({s, modelLoaded}: { s: rugnux_live_status, modelLoaded: boolean }) {
    const m = s.model;
    const fit = m?.fit_sigma != null ? `fit over random ${m.fit_sigma >= 0 ? "+" : ""}${m.fit_sigma.toFixed(1)} σ` : "";
    if (m && m.placement !== "NOT_PLACED") {
        const how = m.placement === "MR"
            ? `placed by molecular replacement, ${m.copies ?? 1} ${m.copies === 1 || m.copies === undefined ? "copy" : "copies"}`
            : "fits where it is";
        const rf = m.refinement?.performed ? m.refinement : undefined;
        if (rf && rf.r_work != null && rf.r_free != null)
            return <Tile value={rf.r_free.toFixed(3)} caption="R-free" tone="good"
                         tip={<>R-free {rf.r_free.toFixed(3)} / R-work {rf.r_work.toFixed(3)} after rugnux refined the model
                             against these data, R-free on the merge's own free set.{rf.cancelled && " The deadline cut the refinement short."}
                             <br/>{how}, {fit}.<br/><br/>{FIT_TIP}</>}/>;
        if (m.r_work != null && m.r_free != null)
            return <Tile value={m.r_free.toFixed(3)} caption="R-free" tone="good"
                         tip={<>R-free {m.r_free.toFixed(3)} / R-work {m.r_work.toFixed(3)} of the model as placed, unrefined.
                             <br/>{how}, {fit}.<br/><br/>{FIT_TIP}</>}/>;
        return <Tile value="placed" caption="Model" tone="good" tip={<>{how}, {fit}.<br/><br/>{FIT_TIP}</>}/>;
    }
    if (m) {
        // "NOT_PLACED: no group of ..." -> "no group of ..."
        const why = m.reason || m.mr_decision.replace(/^[A-Z_]+: /, "");
        return <Tile value="not placed" caption="Model" tone="bad" tip={<>{why}<br/><br/>{FIT_TIP}</>}/>;
    }
    if (s.state === "Running" && modelLoaded)
        return <Tile value="—" caption="Model" tone="pending" tip="Placed after the merge, by molecular replacement or where it is."/>;
    if (s.state === "Running" || !modelLoaded)
        return <Tile value="none" caption="Model" tone="plain"
                     tip="No model was uploaded for this run, so none was placed. Molecular replacement runs on the next collection after a model is uploaded in the settings below."/>;
    return <Tile value="—" caption="Model" tone="plain" tip="The run ended without placing the model - the steps and warnings say why."/>;
}

// column: the tiles as a rail, top to bottom, sharing the rail's height (two or three to a row on a phone,
// where the rail is the width of the screen); else a row of tiles, five to a row, ten on a wide screen
// givenCell: the unit cell the collection was started with, if any
function RugnuxHero({s, modelLoaded, givenCell, column}:
                        { s: rugnux_live_status, modelLoaded: boolean, givenCell?: string, column?: boolean }) {
    // the numbers are of a merge that exists: rotation - the run is over; serial - a provisional merge is in
    const merged = s.d_min !== undefined || (s.shells !== undefined && s.shells.length > 0);
    const pending: Tone = merged ? "plain" : "pending";
    const num = (v: number | undefined, fmt: (x: number) => string) => v !== undefined ? fmt(v) : "—";
    const pct = (x: number) => `${x.toFixed(1)} %`;
    const o = overallStatistics(s);
    const cell = s.summary.find(r => /^unit cell/i.test(r.label))?.value;
    const mrGroup = s.model?.mr_space_group;
    const indexed = s.stills && s.stills.images_analysed > 0
        ? 100 * s.stills.images_indexed / s.stills.images_analysed : undefined;

    return (
        <Box sx={{display: "grid", gap: 1, minHeight: 0, ...(column
            ? {gridTemplateColumns: {xs: "repeat(2, minmax(0, 1fr))", sm: "repeat(3, minmax(0, 1fr))", md: "1fr"}, gridAutoRows: {md: "minmax(0, 1fr)"}, flexGrow: 1,
                "& > *": {display: "flex", flexDirection: "column", justifyContent: "center"}}
            : {gridTemplateColumns: {xs: "repeat(3, minmax(0, 1fr))", sm: "repeat(5, minmax(0, 1fr))", xl: "repeat(10, minmax(0, 1fr))"}})}}>
            <Tile value={num(o.fit ?? o.d_min, x => `${x.toFixed(2)} Å`)} caption="Resolution" tone={pending}
                  tip={o.fit !== undefined
                      ? `Where the CC½ fall-off is fitted: the resolution to quote. The reflections are written to ${o.d_min?.toFixed(2)} Å, a shell beyond, on purpose.`
                      : "High-resolution limit of the merge (d_min)."}/>
            <Tile value={num(o.cc_half, x => x.toFixed(3))} caption="CC½" tone={pending}
                  tip="CC½ of the whole merge; by shell in the plot."/>
            <Tile value={num(o.i_over_sigma, x => x.toFixed(1))} caption="I/σ" tone={pending}
                  tip="Mean I/σ of the merged reflections over the whole written range."/>
            <Tile value={num(o.completeness, pct)} caption="Complete" tone={pending}
                  tip="Completeness of the merge over the full written range."/>
            {s.stills
                ? <Tile value={num(o.r_split, pct)} caption="R split" tone={pending}
                        tip="R_split between the two half-sets of the serial merge."/>
                : <Tile value={num(o.r_meas, pct)} caption="R meas" tone={pending}
                        tip="R_meas of the whole merge, the multiplicity-independent merging R."/>}
            <Tile value={num(o.multiplicity, x => x.toFixed(1))} caption="Multiplicity" tone={pending}
                  tip="Mean multiplicity of the merged reflections."/>
            {s.stills
                ? <Tile value={num(indexed, pct)} caption="Indexed" tone={indexed !== undefined ? "plain" : "pending"}
                        tip={`${s.stills.images_indexed.toLocaleString()} of ${s.stills.images_analysed.toLocaleString()} images analysed since the pre-pass were indexed.`}/>
                : <Tile value={num(s.isa, x => x.toFixed(1))} caption="ISa" tone={pending}
                        tip="ISa: the I/σ the strongest reflections level off at, from the error model (XDS's meaning). It measures the crystal and the instrument, not the exposure."/>}
            <Tile value={s.space_group ? <SpaceGroup hm={s.space_group}/> : "—"} caption="Space group" tone={s.space_group ? "plain" : pending}
                  tip={<>{s.space_group ?? "Determined from the data when the collection is scaled"}{cell && <>, unit cell {cell}</>}
                      {mrGroup && s.space_group && mrGroup !== s.space_group && <>. The model was placed in {mrGroup}</>}</>}/>
            <CellTile s={s} givenCell={givenCell}/>
            <ModelTile s={s} modelLoaded={modelLoaded}/>
        </Box>
    );
}

export default RugnuxHero;
