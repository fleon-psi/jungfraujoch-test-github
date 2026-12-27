/*
 * SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {ChangeEvent, memo, useState} from 'react';

import Paper from '@mui/material/Paper';
import {
    Grid,
    Table,
    TableBody,
    TableCell,
    TableContainer,
    TableRow, TextField
} from "@mui/material";
import {pixel_mask_statistics} from "../client";
import {putConfigUserMaskTiffMutation} from "../client/@tanstack/react-query.gen";
import SettingsPanel from "./SettingsPanel";
import {useUpload} from "./useUpload";

type MyProps = {
    s?: pixel_mask_statistics
};

function PixelMask({s}: MyProps) {
    const [file, setFile] = useState<File>();
    const { submit, pending, snackbar } = useUpload(putConfigUserMaskTiffMutation());

    const handleFileChange = (event: ChangeEvent<HTMLInputElement>) => {
        if (event.target.files && event.target.files[0]) {
            setFile(event.target.files[0]);
        }
    };

    return (
        <SettingsPanel title="Pixel mask"
                       onUpload={() => file && submit(file)}
                       uploadDisabled={!file || pending}
                       snackbar={snackbar}>
            <Grid container spacing={0}>
                <Grid item xs={1}/>
                <Grid item xs={10}>
                    <TableContainer component={Paper} style={{marginLeft: "auto", marginRight: "auto"}}>
                        <Table size="small" aria-label="simple table">
                            <TableBody>
                                <TableRow>
                                    <TableCell component="th" scope="row"> User mask: </TableCell>
                                    <TableCell align="right">{s?.user_mask ?? "N/A"}</TableCell>
                                </TableRow>
                                <TableRow>
                                    <TableCell component="th" scope="row"> Error pixels: </TableCell>
                                    <TableCell align="right">{s?.wrong_gain ?? "N/A"}</TableCell>
                                </TableRow>
                                <TableRow>
                                    <TableCell component="th" scope="row"> Noisy pixels: </TableCell>
                                    <TableCell align="right">{s?.too_high_pedestal_rms ?? "N/A"}</TableCell>
                                </TableRow>
                            </TableBody>
                        </Table>
                    </TableContainer>
                </Grid>
                <Grid item xs={1}/>
            </Grid>
            <div>
                <a href="/config/mask.tiff">Download pixel mask</a><br/>
                <a href="/config/user_mask.tiff">Download user pixel mask</a>
            </div>
            <TextField
                type="file"
                inputProps={{accept: '.tiff'}}
                onChange={handleFileChange}
            />
        </SettingsPanel>
    );
}

export default memo(PixelMask);
