/*
 * SPDX-FileCopyrightText: 2023 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {memo} from 'react';

import Paper from '@mui/material/Paper';
import {Table, TableBody, TableCell, TableContainer, TableRow,} from "@mui/material";
import {measurement_statistics} from "../client";
import SettingsPanel from "./SettingsPanel";

type MyProps = {
    s: measurement_statistics,
    measuring?: boolean,
};

function MeasurementStatistics({s, measuring}: MyProps) {
    // the efficiency is over the images expected, so while the collection runs it is its progress
    const efficiency = s.collection_efficiency === undefined ? "-"
        : measuring ? `${(100 * s.collection_efficiency).toFixed(0)} % so far`
            : (Math.floor(s.collection_efficiency * 1000.0) / 1000.0).toFixed(3);
    return (
        <SettingsPanel title="Measurement statistics" sx={{ minHeight: 550 }}>
                <TableContainer component={Paper} style={{marginLeft: "auto", marginRight: "auto"}}>
                    <Table size="small" aria-label="simple table">
                        <TableBody>
                            <TableRow>
                                <TableCell component="th" scope="row"> File prefix: </TableCell>
                                <TableCell align="right">{(s.file_prefix !== undefined) ? s.file_prefix : "(images not written)"}</TableCell>
                            </TableRow>
                            <TableRow>
                                <TableCell component="th" scope="row"> Run number: </TableCell>
                                <TableCell align="right">{(s.run_number !== undefined) ? s.run_number : "(not set)"}</TableCell>
                            </TableRow>
                            <TableRow>
                                <TableCell component="th" scope="row"> Experiment group: </TableCell>
                                <TableCell align="right">{s.experiment_group}</TableCell>
                            </TableRow>

                            <TableRow>
                                <TableCell component="th" scope="row"> Images expected: </TableCell>
                                <TableCell align="right">{s.images_expected}</TableCell>
                            </TableRow>
                            <TableRow>
                                <TableCell component="th" scope="row"> Images collected: </TableCell>
                                <TableCell align="right">{s.images_collected}</TableCell>
                            </TableRow>
                            <TableRow>
                                <TableCell component="th" scope="row"> Images sent to writer: </TableCell>
                                <TableCell align="right">{s.images_sent}</TableCell>
                            </TableRow>
                            <TableRow>
                                <TableCell component="th" scope="row"> Images discarded by lossy compression: </TableCell>
                                <TableCell align="right">{s.images_discarded_lossy_compression}</TableCell>
                            </TableRow>
                            <TableRow>
                                <TableCell component="th" scope="row"> Compression ratio: </TableCell>
                                <TableCell align="right">{(s.compression_ratio !== undefined)
                                    ? (s.compression_ratio.toFixed(1)) + "x" : "-" } </TableCell>

                            </TableRow>
                            <TableRow>
                                <TableCell component="th" scope="row"> {measuring ? "Data acquisition progress:" : "Data acquisition efficiency:"} </TableCell>
                                <TableCell align="right">{efficiency}</TableCell>
                            </TableRow>
                            <TableRow>
                                <TableCell component="th" scope="row"> Indexing rate: </TableCell>
                                <TableCell align="right">{(s.indexing_rate !== undefined)
                                    ? s.indexing_rate.toFixed(2) : "-"}</TableCell>
                            </TableRow>
                            <TableRow>
                                <TableCell component="th" scope="row"> Background estimate: </TableCell>
                                <TableCell align="right">{(s.bkg_estimate !== undefined)
                                    ? s.bkg_estimate.toPrecision(7) : "-"}</TableCell>
                            </TableRow>
                            <TableRow>
                                <TableCell component="th" scope="row"> Unit cell (given): </TableCell>
                                <TableCell align="right">{s.unit_cell}</TableCell>
                            </TableRow>
                        </TableBody>
                    </Table>
                </TableContainer>
        </SettingsPanel>
    );
}

export default memo(MeasurementStatistics);
