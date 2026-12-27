/*
 * SPDX-FileCopyrightText: 2023 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {memo, ReactNode, useEffect, useState} from 'react';

import Select, { SelectChangeEvent } from '@mui/material/Select';
import {Table, TableBody, TableCell, TableContainer, TableRow} from "@mui/material";
import Paper from "@mui/material/Paper";
import InputLabel from '@mui/material/InputLabel';
import MenuItem from '@mui/material/MenuItem';
import FormControl from '@mui/material/FormControl';
import {detector_list, detector_list_element} from "../client";
import {putConfigSelectDetectorMutation} from "../client/@tanstack/react-query.gen";
import SettingsPanel from "./SettingsPanel";
import {useUpload} from "./useUpload";

type MyProps = {
    s?: detector_list
}

type MapElement = {
    id: number
    name: string
}

type DetectorTableElement = {
    title: string
    val: string
}

const default_detector_element: detector_list_element = {
    id: 0,
    description: "Not connected",
    serial_number: "N/A",
    base_ipv4_addr: "N/A",
    udp_interface_count: 0,
    nmodules: 0,
    width: 0,
    height: 0,
    readout_time_ns: 0,
    min_frame_time_ns: 0,
    min_count_time_ns: 0
}

function DetectorSelection({s}: MyProps) {
    const [choice, setChoice] = useState("0");
    const { submit, pending, snackbar } = useUpload(putConfigSelectDetectorMutation());

    useEffect(() => {
        if (s !== undefined)
            setChoice(s.current_id.toString());
        // eslint-disable-next-line react-hooks/exhaustive-deps
    }, []);

    const handleChange = (event : SelectChangeEvent<String>) => {
        setChoice(String(event.target.value).toString());
    };

    const current_detector_info = () : detector_list_element => {
        if (s === undefined)
            return default_detector_element;
        if (s.detectors.length <= s.current_id)
            return default_detector_element;
        return s.detectors[s.current_id];
    };

    const detector_info = () : ReactNode => {
        let x : detector_list_element = current_detector_info();

        let arr: DetectorTableElement[] = [
            {title: "Current Detector", val: x.description},
            {title: "Serial number", val: x.serial_number},
            {title: "Size", val: `${x.width} x ${x.height}`},
            {title: "Modules", val: `${x.nmodules}`},
            {title: "UDP interfaces", val: `${x.udp_interface_count}`},
            {title: "Min. frame time", val: `${x.min_frame_time_ns} ns`},
            {title: "Min. count time", val: `${x.min_count_time_ns} ns`},
            {title: "Readout time", val: `${x.readout_time_ns} ns`}
        ];

        return <TableContainer
            component={Paper}
            style={{marginLeft: "auto", marginRight: "auto"}}
            sx = {{width: '80%'}}>
            <Table size="small" aria-label="simple table">
                <TableBody>
                    {
                        arr.map(d => (
                            <TableRow key={d.title}>
                                <TableCell component="th" scope="row">{d.title}: </TableCell>
                                <TableCell align="right">{d.val}</TableCell>
                            </TableRow>
                        ))
                    }
                </TableBody>
            </Table>
        </TableContainer>
    };

    const detector_options = () : MapElement[] => {
        let v: MapElement[] = [];

        if (s !== undefined) {
            let id: number = s.current_id;
            v = s.detectors.map(d => ({
                id: d.id,
                name:  `${d.description} (${d.width}x${d.height} pxl) ` + ((d.id === id) ? "*** CURRENT ***" : "")
            }));
        }

        return v;
    };

    const dirty = s !== undefined && Number(choice) !== s.current_id;

    return (
        <SettingsPanel title="Detector selection" dirty={dirty}
                       uploadText="Select detector"
                       onUpload={() => submit({ id: Number(choice) })}
                       uploadDisabled={pending || s === undefined}
                       snackbar={snackbar}>

            {detector_info()}

            <FormControl sx={{width: '80%'}}>
                <InputLabel id="detector-select-label">Detector</InputLabel>
                <Select
                    labelId="detector-select-label"
                    id="detector-select"
                    value={choice}
                    label="Detector"
                    onChange={handleChange}
                    disabled={s === undefined}
                >
                    {detector_options().map(d => (<MenuItem key={d.id} value={d.id}> {d.name} </MenuItem>))}
                </Select>
            </FormControl>
        </SettingsPanel>
    );
}

export default memo(DetectorSelection);
