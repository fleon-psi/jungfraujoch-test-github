/*
 * SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {memo} from 'react';

import Paper from '@mui/material/Paper';
import {Table, TableBody, TableCell, TableContainer, TableRow,} from "@mui/material";
import {detector_status, detector_state, detector_power_state} from "../client";
import SettingsPanel from "./SettingsPanel";

// Colour the state/power values so a healthy detector reads green at a glance and
// a disconnected or partially-powered one stands out.
function stateColor(state: detector_state): string {
    return state === detector_state.NOT_CONNECTED ? "text.secondary" : "success.main";
}

function powerColor(p: detector_power_state): string {
    switch (p) {
        case detector_power_state.POWER_ON: return "success.main";
        case detector_power_state.PARTIAL:  return "warning.main";
        default:                            return "text.secondary";
    }
}

type MyProps = {
    s?: detector_status
}

function powerchipToString(s : detector_status) : string {
    switch (s.powerchip) {
        case detector_power_state.POWER_ON:
            return "On";
        case detector_power_state.POWER_OFF:
            return "Off";
        case detector_power_state.PARTIAL:
            return "Partially on";
    }
}

function reduce_array(arr: number[], unit: string) : string {
    if (arr.length == 0)
        return "N/A";

    if (arr.every(val => val === arr[0]))
        return arr[0].toString() + " " + unit;
    else {
        let min: number = Math.min(...arr);
        let max: number = Math.max(...arr);
        return `${min} - ${max} ${unit}` ;
    }
}

function DetectorStatus({s}: MyProps) {
    const det : detector_status = s ?? {
        state: detector_state.NOT_CONNECTED,
        powerchip: detector_power_state.POWER_OFF,
        server_version: "N/A",
        number_of_triggers_left: 0,
        fpga_temp_degC: [],
        high_voltage_V: []
    };

    return (
        <SettingsPanel title="Detector status">

            <TableContainer component={Paper}
                            style={{marginLeft: "auto", marginRight: "auto"}}
                            sx={{width: '80%'}}
            >
                <Table size="small" aria-label="simple table">
                    <TableBody>
                        <TableRow>
                            <TableCell component="th" scope="row"> Detector state: </TableCell>
                            <TableCell align="right" sx={{color: stateColor(det.state), fontWeight: 600}}>
                                {det.state.toString()}</TableCell>
                        </TableRow>
                        <TableRow>
                            <TableCell component="th" scope="row"> Detector ASIC power: </TableCell>
                            <TableCell align="right" sx={{color: powerColor(det.powerchip), fontWeight: 600}}>
                                {powerchipToString(det)}</TableCell>
                        </TableRow>
                        <TableRow>
                            <TableCell component="th" scope="row"> Triggers remaining: </TableCell>
                            <TableCell align="right">{det.number_of_triggers_left}</TableCell>
                        </TableRow>
                        <TableRow>
                            <TableCell component="th" scope="row"> FPGA temperature: </TableCell>
                            <TableCell align="right">{reduce_array(det.fpga_temp_degC, "degC")}</TableCell>
                        </TableRow>
                        <TableRow>
                            <TableCell component="th" scope="row"> High voltage: </TableCell>
                            <TableCell align="right">{reduce_array(det.high_voltage_V, "V")}</TableCell>
                        </TableRow>
                        <TableRow>
                            <TableCell component="th" scope="row"> Detector server version: </TableCell>
                            <TableCell align="right">{det.server_version} </TableCell>
                        </TableRow>
                    </TableBody>
                </Table>
            </TableContainer>

        </SettingsPanel>
    );
}

export default memo(DetectorStatus);
