/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {memo} from 'react';

import {Alert, Box, Grid, LinearProgress, Stack, Table, TableBody, TableCell, TableRow, Typography} from "@mui/material";
import {useQuery} from "@tanstack/react-query";
import {getConfigRugnuxOptions, getRugnuxStatusOptions} from "../client/@tanstack/react-query.gen";
import {useTokenRequired} from "../auth";
import SettingsPanel from "./SettingsPanel";
import RugnuxTimeline from "./RugnuxTimeline";
import {CutAlert, ProbeAlert, RunMessage, StateChip, StepTable, VerdictAlert} from "./RugnuxParts";

// The summary rows worth a glance on the dashboard; the Rugnux live tab has all of them.
const KEY_ROW = /space group|unit cell|resolution|completeness|signal/i;

// Live rugnux processing of the last collection, as a full-width dashboard row: the timeline, the
// step it is on and the steps behind it, and once it is over the verdict with the key results.
// Nothing while rugnux has not run, and nothing - not even the status polling - while the mode is off
// (the settings are polled, as initialize turns the mode off). Renders its own grid item, so an idle
// card leaves no gap.
function RugnuxStatus() {
    const {data: settings} = useQuery({...getConfigRugnuxOptions(), refetchInterval: 2000});
    const enabled = settings?.enable === true;
    const {data: s, isError} = useQuery({
        ...getRugnuxStatusOptions(),
        refetchInterval: 1000,
        enabled,
    });
    const tokenRequired = useTokenRequired();

    if (!enabled)
        return null;
    if (isError && tokenRequired)
        return (
            <Grid item xs={12}>
                <SettingsPanel title="Rugnux live">
                    <Typography>Dataset token required (key button in the top bar)</Typography>
                </SettingsPanel>
            </Grid>
        );
    if (isError || s === undefined || s.state === 'Idle')
        return null;

    const current = s.state === 'Running' && s.steps.length > 0 ? s.steps[s.steps.length - 1] : undefined;
    const latency = s.last_image_to_written_s;
    const keyRows = s.summary.filter(row => KEY_ROW.test(row.label));
    // a failed run has nothing beside its steps
    const twoColumns = current !== undefined || !!s.verdict || keyRows.length > 0 || s.warnings.length > 0;

    return (
        <Grid item xs={12}>
            <SettingsPanel title="Rugnux live" spacing={2}>
                <Stack spacing={2} sx={{width: "100%", textAlign: "left"}}>
                    <Stack direction="row" spacing={2} alignItems="center" flexWrap="wrap" useFlexGap>
                        <StateChip state={s.state}/>
                        <Typography variant="h6" sx={{flexGrow: 1}}>
                            {s.images_received} / {s.images_expected} images · {s.elapsed_s.toFixed(0)} s
                            {s.start_to_first_image_s !== undefined && ` · START → first image ${s.start_to_first_image_s.toFixed(1)} s`}
                        </Typography>
                        {latency !== undefined && (
                            <Typography variant="h6">
                                Last image → all written: <Box component="span" sx={{fontWeight: 700}}>{latency.toFixed(1)} s</Box>
                            </Typography>
                        )}
                    </Stack>
                    <RunMessage s={s}/>
                    <CutAlert s={s}/>
                    <ProbeAlert s={s}/>
                    <RugnuxTimeline s={s} deadline_s={settings?.deadline_s ?? 0}/>

                    <Box sx={{display: "grid", gridTemplateColumns: {xs: "1fr", md: twoColumns ? "1fr 1fr" : "1fr"},
                        gap: 2, alignItems: "start"}}>
                        {twoColumns && <Stack spacing={2}>
                            {current && (
                                <Box>
                                    <Typography>{current.title}</Typography>
                                    <LinearProgress variant={s.step_progress !== undefined ? "determinate" : "indeterminate"}
                                                    value={(s.step_progress ?? 0) * 100}/>
                                </Box>
                            )}
                            <VerdictAlert s={s}/>
                            {keyRows.length > 0 && (
                                <Table size="small">
                                    <TableBody>
                                        {keyRows.map((row, i) => (
                                            <TableRow key={i}>
                                                <TableCell component="th" scope="row" sx={{whiteSpace: "nowrap", verticalAlign: "top"}}>
                                                    {row.label}
                                                </TableCell>
                                                <TableCell>{row.value}</TableCell>
                                            </TableRow>
                                        ))}
                                    </TableBody>
                                </Table>
                            )}
                            {s.warnings.map((w, i) => <Alert key={i} severity="warning">{w}</Alert>)}
                        </Stack>}
                        <StepTable steps={s.steps}/>
                    </Box>
                </Stack>
            </SettingsPanel>
        </Grid>
    );
}

export default memo(RugnuxStatus);
