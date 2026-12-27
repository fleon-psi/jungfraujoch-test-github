/*
 * SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {memo} from 'react';
import Paper from '@mui/material/Paper';
import {Table, TableBody, TableCell, TableContainer, TableRow} from "@mui/material";
import {image_pusher_status, image_pusher_type} from "../client";
import SettingsPanel from "./SettingsPanel";

type MyProps = {
    s?: image_pusher_status
}

function renderFifo(arr?: number[]) : string {
    if (!arr || arr.length === 0) return "N/A";
    return arr.join(" ");
}

function renderPusherType(type?: image_pusher_type): string {
    switch (type) {
        case image_pusher_type.ZERO_MQ:
            return "ZeroMQ image socket";
        case image_pusher_type.TCP:
            return "TCP image socket";
        case image_pusher_type.HDF5:
            return "Direct HDF5";
        case image_pusher_type.NONE:
            return "None (disabled)";
        default:
            return "N/A";
    }
}

function ImagePusherStatus({s}: MyProps) {
    return (
        <SettingsPanel title="Image pusher status" spacing={2}>
                <TableContainer component={Paper} sx={{width: '90%'}} style={{marginLeft: "auto", marginRight: "auto"}}>
                    <Table size="small">
                        <TableBody>
                            <TableRow>
                                <TableCell component="th" scope="row">Pusher type:</TableCell>
                                <TableCell align="right">{renderPusherType(s?.pusher_type)}</TableCell>
                            </TableRow>
                            <TableRow>
                                <TableCell component="th" scope="row">Images written:</TableCell>
                                <TableCell align="right">{s?.images_written ?? "N/A"}</TableCell>
                            </TableRow>
                            <TableRow>
                                <TableCell component="th" scope="row">Images not written due to errors:</TableCell>
                                <TableCell align="right">{s?.images_write_error ?? "N/A"}</TableCell>
                            </TableRow>
                            <TableRow>
                                <TableCell component="th" scope="row">FIFO utilization:</TableCell>
                                <TableCell align="right">{renderFifo(s?.writer_fifo_utilization)}</TableCell>
                            </TableRow>
                        </TableBody>
                    </Table>
                </TableContainer>
        </SettingsPanel>
    );
}

export default memo(ImagePusherStatus);
