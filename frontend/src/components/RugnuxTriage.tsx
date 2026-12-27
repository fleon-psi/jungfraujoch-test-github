/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {Box, Tooltip} from "@mui/material";
import CheckCircleIcon from "@mui/icons-material/CheckCircle";
import WarningIcon from "@mui/icons-material/Warning";
import ErrorIcon from "@mui/icons-material/Error";
import {rugnux_triage_item} from "../client";

// The pathology checklist of the rugnux report (the SUMMARY of _report.txt): a condition whose warning fired
// (orange) or that left nothing usable (red) is a chip with its name; the ones looked for and not found (green)
// and the ones not looked for on this run (grey) are counted. The report's words are on hover.

const ORDER: Record<string, number> = {serious: 0, attention: 1};

const ICON: Record<string, React.ReactNode> = {
    serious: <ErrorIcon color="error" sx={{fontSize: 18}}/>,
    attention: <WarningIcon color="warning" sx={{fontSize: 18}}/>,
    ok: <CheckCircleIcon color="success" sx={{fontSize: 18}}/>,
};

function tip(item: rugnux_triage_item) {
    return (
        <Box sx={{whiteSpace: "pre-line"}}>
            <b>{item.label}</b>{item.text && `: ${item.text}`}
            {item.detail && <Box sx={{mt: 1}}>{item.detail}</Box>}
            <Box sx={{mt: 1, opacity: 0.7}}>{item.codes.join(" ")}</Box>
        </Box>
    );
}

const CHIP_SX = {display: "inline-flex", alignItems: "center", gap: 0.5, px: 1.25, height: 28, borderRadius: "14px",
    border: "1px solid", fontSize: "0.85rem", fontWeight: 600, whiteSpace: "nowrap" as const};

// A condition that fired: a chip in its colour, the report's words on hover
function Problem({item}: { item: rugnux_triage_item }) {
    return (
        <Tooltip title={tip(item)} arrow placement="bottom-start">
            <Box sx={{...CHIP_SX, borderColor: item.severity === "serious" ? "error.main" : "warning.main"}}>
                {ICON[item.severity]}{item.label}
            </Box>
        </Tooltip>
    );
}

// The conditions of one kind counted, their names (and words) on hover
function Count({items, label, colour, icon}: { items: rugnux_triage_item[], label: string, colour: string, icon?: React.ReactNode }) {
    if (items.length === 0)
        return null;
    const list = (
        <Box>
            {items.map(i => <Box key={i.label}><b>{i.label}</b>{i.text && `: ${i.text}`}</Box>)}
        </Box>
    );
    return (
        <Tooltip title={list} arrow placement="bottom-start">
            <Box sx={{...CHIP_SX, borderColor: colour, color: colour, fontWeight: 500}}>
                {icon}{items.length} {label}
            </Box>
        </Tooltip>
    );
}

// The conditions that fired as chips, the clean and the unmeasured ones as counts.
export default function RugnuxTriage({items}: { items: rugnux_triage_item[] }) {
    const problems = items.filter(i => i.severity === "serious" || i.severity === "attention")
        .sort((a, b) => ORDER[a.severity] - ORDER[b.severity]);
    return (
        <Box sx={{display: "flex", flexWrap: "wrap", gap: 1}}>
            {problems.map(item => <Problem key={item.label} item={item}/>)}
            <Count items={items.filter(i => i.severity === "ok")} label="OK" colour="success.main" icon={ICON.ok}/>
            <Count items={items.filter(i => i.severity === "not_measured")} label="not measured" colour="text.disabled"/>
        </Box>
    );
}
