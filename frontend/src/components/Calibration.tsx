/*
 * SPDX-FileCopyrightText: 2023 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import { memo, useState } from 'react';

import { Box, MenuItem, Stack, TextField, Typography } from "@mui/material";
import FormControl from "@mui/material/FormControl";
import InputLabel from "@mui/material/InputLabel";
import Select from "@mui/material/Select";
import { DataGrid, GridColDef } from "@mui/x-data-grid";
import { calibration_statistics } from "../client";
import SettingsPanel from "./SettingsPanel";
import TiffImageViewer from "./TiffImageViewer";

type MyProps = {
    s?: calibration_statistics
};

const columns : GridColDef[] = [
    { field: 'module_number', type: 'number', headerName: 'Module' },
    { field: 'storage_cell_number', type: 'number', headerName: 'SC'},
    { field: 'masked_pixels', headerName: 'Masked pxls', type: 'number'},
    { field: 'pedestal_g0_mean', headerName: 'Pedestal G0', type: 'number'},
    { field: 'pedestal_g1_mean', headerName: 'Pedestal G1', type: 'number'},
    { field: 'pedestal_g2_mean', headerName: 'Pedestal G2', type: 'number'},
    { field: 'gain_g0_mean', headerName: 'Gain G0', type: 'number'},
    { field: 'gain_g1_mean', headerName: 'Gain G1', type: 'number'},
    { field: 'gain_g2_mean', headerName: 'Gain G2', type: 'number'}
];

function Calibration({s}: MyProps) {
    const [gain, setGain] = useState(0);
    const [sc, setSc] = useState(0);
    const hasStats = (s !== undefined) && (s.length > 0);

    return (
        <SettingsPanel title="JUNGFRAU calibration">
            <b>Pedestal image</b>
            <Stack direction="row" spacing={2} justifyContent="center">
                <FormControl size="small" sx={{ width: 160 }}>
                    <InputLabel id="ped-gain">Gain level</InputLabel>
                    <Select labelId="ped-gain" label="Gain level" value={gain}
                            onChange={(e) => setGain(Number(e.target.value))}>
                        <MenuItem value={0}>G0</MenuItem>
                        <MenuItem value={1}>G1</MenuItem>
                        <MenuItem value={2}>G2</MenuItem>
                    </Select>
                </FormControl>
                <TextField label="Storage cell" type="number" size="small" value={sc}
                           onChange={(e) => setSc(Math.max(0, Number(e.target.value)))}
                           inputProps={{ min: 0, max: 15 }} sx={{ width: 160 }} />
            </Stack>
            <TiffImageViewer url={`/preview/pedestal.tiff?gain_level=${gain}&sc=${sc}`} variant="value" />

            <b>Calibration statistics</b>
            {hasStats
                ? <Box sx={{ width: "100%", height: 380 }}>
                    <DataGrid
                        getRowId={(row) => Number(row.module_number) * 64 + Number(row.storage_cell_number)}
                        rows={s}
                        columns={columns}
                        initialState={{ pagination: { paginationModel: { pageSize: 8 } } }}
                        pageSizeOptions={[4, 8, 16]}
                    />
                  </Box>
                : <Typography color="text.secondary">No calibration statistics available.</Typography>}
        </SettingsPanel>
    );
}

export default memo(Calibration);
