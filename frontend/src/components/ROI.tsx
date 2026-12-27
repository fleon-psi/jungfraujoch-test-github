/*
 * SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {memo, ReactNode, useEffect, useRef, useState} from 'react';

import Paper from '@mui/material/Paper';
import {
    roi_azimuthal,
    roi_box,
    roi_circle,
    roi_definitions
} from "../client";
import {Box, Divider, Grid, Typography} from "@mui/material";
import Button from "@mui/material/Button";
import {DataGrid, GridActionsCellItem, GridColDef, GridRowModel} from "@mui/x-data-grid";
import DeleteIcon from '@mui/icons-material/DeleteOutlined';
import ErrorIcon from '@mui/icons-material/Error';
import {putConfigRoiMutation} from "../client/@tanstack/react-query.gen";
import {UploadSnackbarView, PanelTitle, panelHeaderSx} from "./SettingsPanel";
import {useUpload} from "./useUpload";
import _ from "lodash";

type MyProps = {
    s?: roi_definitions
};

type BoxWrapper = roi_box & {id: number};
type CircleWrapper = roi_circle & {id: number};
type AzimWrapper = roi_azimuthal & {id: number};

function getRandomInt(max : number) {
    return Math.floor(Math.random() * max);
}

function render_err(msg?: string | ReactNode) : ReactNode {
    if (msg === undefined)
        return <div><br/><br/></div>
    return <div><br/><Typography color="error"><ErrorIcon color="error"/>&nbsp;{msg}</Typography><br/></div>;
}

const default_roi_definitions: roi_definitions = {
    box: {rois: []},
    circle: {rois: []},
    azim: {rois: []}
};

function ROI({s: serverS}: MyProps) {
    const counter = useRef(0);

    const [lastDownloadedS, setLastDownloadedS] = useState<roi_definitions>(default_roi_definitions);
    const [box, setBox] = useState<BoxWrapper[]>([]);
    const [circle, setCircle] = useState<CircleWrapper[]>([]);
    const [azim, setAzim] = useState<AzimWrapper[]>([]);
    const [boxErr, setBoxErr] = useState<string>();
    const [circleErr, setCircleErr] = useState<string>();
    const [azimErr, setAzimErr] = useState<string | ReactNode>();
    const { submit, pending, snackbar } = useUpload(putConfigRoiMutation());

    useEffect(() => {
        if ((serverS !== undefined) && !_.isEqual(serverS, lastDownloadedS)) {
            setCircleErr(undefined);
            setCircle((serverS.circle.rois === undefined) ? [] :
                serverS.circle.rois.map((elem) : CircleWrapper => ({id: counter.current++, ...elem})));
            setBoxErr(undefined);
            setBox((serverS.box.rois === undefined) ? [] :
                serverS.box.rois.map((elem) : BoxWrapper => ({id: counter.current++, ...elem})));
            setAzim((serverS.azim.rois === undefined) ? [] :
                serverS.azim.rois.map((elem) : AzimWrapper => ({id: counter.current++, ...elem})));
            setAzimErr(undefined);
            setLastDownloadedS(serverS);
        }
        // eslint-disable-next-line react-hooks/exhaustive-deps
    }, [serverS]);

    const checkDuplicatesBox = (input : BoxWrapper[]) => {
        let roi_names : string[] = [];
        input.map(element => roi_names.push(element.name));
        circle.map(element => roi_names.push(element.name));
        azim.map(element => roi_names.push(element.name));
        const duplicates = roi_names.filter((item, index) => roi_names.indexOf(item) !== index);
        return (duplicates.length !== 0);
    };

    const checkDuplicatesCircle = (input : CircleWrapper[]) => {
        let roi_names : string[] = [];
        input.map(element => roi_names.push(element.name));
        box.map(element => roi_names.push(element.name));
        azim.map(element => roi_names.push(element.name));
        const duplicates = roi_names.filter((item, index) => roi_names.indexOf(item) !== index);
        return (duplicates.length !== 0);
    };

    const checkDuplicatesAzim = (input : AzimWrapper[]) => {
        let roi_names : string[] = [];
        input.map(element => roi_names.push(element.name));
        box?.map(element => roi_names.push(element.name));
        circle.map(element => roi_names.push(element.name));
        const duplicates = roi_names.filter((item, index) => roi_names.indexOf(item) !== index);
        return (duplicates.length !== 0);
    };

    const validateBoxInteger = (input: BoxWrapper[]) =>
        input.every((x) : boolean =>
            Number.isInteger(x.min_x_pxl) && Number.isInteger(x.max_x_pxl) &&
            Number.isInteger(x.min_y_pxl) && Number.isInteger(x.max_y_pxl));

    const validateBoxBounds = (input: BoxWrapper[]) =>
        input.every((x) : boolean =>
            (x.min_x_pxl >= 0) && (x.max_x_pxl >= x.min_x_pxl) &&
            (x.min_y_pxl >= 0) && (x.max_y_pxl >= x.min_y_pxl));

    const validateCircleValues = (input: CircleWrapper[]) =>
        input.every((x) : boolean => x.radius_pxl >= 0);

    const validateAzimValues = (input: AzimWrapper[]) =>
        input.every((x) : boolean => x.q_min_recipA >= 0 && x.q_max_recipA > x.q_min_recipA);

    const validateBox = (input:BoxWrapper[]) : undefined | string => {
        if (checkDuplicatesBox(input))
            return "Duplicate ROI names.";
        if (!validateBoxInteger(input))
            return "Box bounds are not integer values.";
        if (!validateBoxBounds(input))
            return "Box bounds are not correct (0 <= min <= max)";
        return undefined;
    };

    const validateCircle = (input:CircleWrapper[]) : undefined | string => {
        if (checkDuplicatesCircle(input))
            return "Duplicate ROI names.";
        if (!validateCircleValues(input))
            return "Circle ROI radius must be positive.";
        return undefined;
    };

    const validateAzim = (input:AzimWrapper[]) : undefined | string | ReactNode => {
        if (checkDuplicatesAzim(input))
            return "Duplicate ROI names.";
        if (!validateAzimValues(input))
            return <div>Azimuthal integration parameters must be 0 &lt; Q<sub>min</sub> &lt; Q<sub>max</sub>.</div>;
        return undefined;
    };

    const addBoxButton = () => {
        setBox([...box,
            {
                id: counter.current++,
                name: "roi" + getRandomInt(99999),
                min_x_pxl: 0,
                max_x_pxl: 0,
                min_y_pxl: 0,
                max_y_pxl: 0
            }
        ]);
    };

    const addCircleButton = () => {
        setCircle([
            ...circle,
            {
                id: counter.current++,
                name: "roi" + getRandomInt(65536),
                center_x_pxl: 0,
                center_y_pxl: 0,
                radius_pxl: 10
            }
        ]);
    };

    const addAzimButton = () => {
        setAzim([
            ...azim,
            {
                id: counter.current++,
                name: "roi" + getRandomInt(65536),
                q_min_recipA: 1,
                q_max_recipA: 3
            }
        ]);
    };

    const roiStruct = () : roi_definitions => ({
        box: {
            rois: box.map((elem): roi_box => elem)
        },
        circle: {
            rois: circle.map((elem): roi_circle => elem)
        },
        azim: {
            rois: azim.map((elem): roi_azimuthal => elem)
        }
    });

    const handleDeleteBoxROIClick = (id: GridRowModel) => () => {
        let new_state : BoxWrapper[] = box.filter((row) => row.id !== id.id);
        let err = validateBox(new_state);
        setBoxErr(err);
        setBox(new_state);
    };

    const handleDeleteCircleROIClick = (id: GridRowModel) => () => {
        let new_state : CircleWrapper[] = circle.filter((row) => row.id !== id.id);
        let err = validateCircle(new_state);
        setCircleErr(err);
        setCircle(new_state);
    };

    const handleDeleteAzimROIClick = (id: GridRowModel) => () => {
        let new_state : AzimWrapper[] = azim.filter((row) => row.id !== id.id);
        let err = validateAzim(new_state);
        setAzimErr(err);
        setAzim(new_state);
    };

    const processRowBoxUpdate = (newRow: BoxWrapper, oldRow: BoxWrapper) => {
        let new_state = box.map((item) => item.id === oldRow.id ? newRow : item);
        let err = validateBox(new_state);
        setBoxErr(err);
        setBox(new_state);
        return newRow;
    };

    const processRowCircleUpdate = (newRow: CircleWrapper, oldRow: CircleWrapper) => {
        let new_state = circle.map((item) => item === oldRow ? newRow : item);
        let err = validateCircle(new_state);
        setCircleErr(err);
        setCircle(new_state);
        return newRow;
    };

    const processRowAzimUpdate = (newRow: AzimWrapper, oldRow: AzimWrapper) => {
        // A phi sector needs both bounds; if only one is given, fill the other (min -> 0, max -> 360).
        const phiSet = (v?: number | null) => v !== undefined && v !== null && !Number.isNaN(v);
        if (phiSet(newRow.phi_min_deg) && !phiSet(newRow.phi_max_deg))
            newRow = {...newRow, phi_max_deg: 360};
        else if (phiSet(newRow.phi_max_deg) && !phiSet(newRow.phi_min_deg))
            newRow = {...newRow, phi_min_deg: 0};
        let new_state = azim.map((item) => item === oldRow ? newRow : item);
        let err = validateAzim(new_state);
        setAzimErr(err);
        setAzim(new_state);
        return newRow;
    };

    const columns_box : GridColDef[] = [
        { field: 'name', type: 'string', headerName: 'Name' , editable: true, width: 150},
        { field: 'min_x_pxl', type: 'number', headerName: 'Min X', editable: true},
        { field: 'max_x_pxl', type: 'number', headerName: 'Max X', editable: true},
        { field: 'min_y_pxl', type: 'number', headerName: 'Min Y', editable: true},
        { field: 'max_y_pxl', type: 'number', headerName: 'Max Y', editable: true},
        { field: 'actions', type: 'actions', width: 50, cellClassName: 'actions',
            getActions: (id : GridRowModel) => {
                return [
                    <GridActionsCellItem
                        key="delete"
                        icon={<DeleteIcon />}
                        label="Delete"
                        onClick={handleDeleteBoxROIClick(id)}
                        color="inherit"
                    />,
                ];
            }}
    ];

    const columns_circle : GridColDef[] = [
        { field: 'name', type: 'string', headerName: 'Name' , editable: true, width: 150},
        { field: 'center_x_pxl', type: 'number', headerName: 'X [pxl]', editable: true},
        { field: 'center_y_pxl', type: 'number', headerName: 'Y [pxl]', editable: true},
        { field: 'radius_pxl', type: 'number', headerName: 'Radius [pxl]', editable: true},
        { field: 'actions', type: 'actions', width: 50, cellClassName: 'actions',
            getActions: (id : GridRowModel) => {
                return [
                    <GridActionsCellItem
                        key="delete"
                        icon={<DeleteIcon />}
                        label="Delete"
                        onClick={handleDeleteCircleROIClick(id)}
                        color="inherit"
                    />,
                ];
            }}
    ];

    const columns_azim : GridColDef[] = [
        { field: 'name', type: 'string', headerName: 'Name' , editable: true, width: 200},
        { field: 'q_min_recipA', type: 'number', editable: true,
            renderHeader: () => (<div>Q<sub>min</sub> [Å⁻¹]</div>) },
        {
            field: '2pi_q_min',
            type: 'number',
            editable: true,
            valueGetter: (value, row) => {
                if ((row.q_min_recipA === undefined)
                    || (row.q_min_recipA === 0))
                    return 0;
                return (
                    2 * Math.PI / row.q_min_recipA
                )
            },
            valueSetter: (value, row) => {
                if (Number(value) >= 0) {
                    return { ...row, q_min_recipA: 2 * Math.PI / Number(value)}
                } else return row;
            },
            renderHeader: () => (<div>d<sub>max</sub> [Å]</div>)
        },


        { field: 'q_max_recipA', type: 'number', renderHeader: () => (
                <div>Q<sub>max</sub> [Å⁻¹]</div>
            ), editable: true},
        {
            field: '2pi_q_maz',
            type: 'number',
            valueGetter: (value, row) => {
                if ((row.q_max_recipA === undefined)
                    || (row.q_max_recipA === 0))
                    return 0;
                return (
                    2 * Math.PI / row.q_max_recipA
                )
            },
            editable: true,
            valueSetter: (value, row) => {
                if (Number(value) >= 0) {
                    return { ...row, q_max_recipA: 2 * Math.PI / Number(value)}
                } else
                    return row;
            },
            renderHeader: () => (<div>d<sub>min</sub> [Å]</div>)
        },
        { field: 'phi_min_deg', type: 'number', editable: true,
            renderHeader: () => (<div>φ<sub>min</sub> [°]</div>) },
        { field: 'phi_max_deg', type: 'number', editable: true,
            renderHeader: () => (<div>φ<sub>max</sub> [°]</div>) },
        { field: 'actions', type: 'actions', width: 50, cellClassName: 'actions',
            getActions: (id : GridRowModel) => {
                return [
                    <GridActionsCellItem
                        key="delete"
                        icon={<DeleteIcon />}
                        label="Delete"
                        onClick={handleDeleteAzimROIClick(id)}
                        color="inherit"
                    />,
                ];
            }}
    ];

    return <Paper sx={{ width: '100%', overflow: 'hidden' }}>
        <Box sx={panelHeaderSx}>
            <PanelTitle title="Region of interest"/>
        </Box>
        <Divider/>
        <Box sx={{ p: 3, textAlign: 'center' }}>
            {/* Box + Radial (narrow) share the first row; the wide Azimuthal table
                (up to 8 columns) gets its own full-width row so it stays readable. */}
            <Grid container spacing={3}>
                <Grid item xs={12} md={6}>
                    <strong>Box ROI</strong>
                    <Paper sx={{height: 300, width: '100%', mt: 1}} elevation={0}>
                        <DataGrid
                            getRowId={row => row.id}
                            rows={box}
                            columns={columns_box}
                            editMode={"row"}
                            processRowUpdate={processRowBoxUpdate}
                        />
                        {render_err(boxErr)}
                    </Paper>
                </Grid>
                <Grid item xs={12} md={6}>
                    <strong>Radial ROI</strong>
                    <Paper sx={{height: 300, width: '100%', mt: 1}} elevation={0}>
                        <DataGrid
                            getRowId={row => row.id}
                            rows={circle}
                            columns={columns_circle}
                            editMode={"row"}
                            processRowUpdate={processRowCircleUpdate}
                        />{render_err(circleErr)}
                    </Paper>
                </Grid>
                <Grid item xs={12}>
                    <strong>Azimuthal ROI</strong>
                    <Paper sx={{height: 300, width: '100%', mt: 1}} elevation={0}>
                        <DataGrid
                            getRowId={row => row.id}
                            rows={azim}
                            columns={columns_azim}
                            editMode={"row"}
                            processRowUpdate={processRowAzimUpdate}
                        />{render_err(azimErr)}
                    </Paper>
                </Grid>
            </Grid>

            <Box sx={{ mt: 3 }}>
                <Button color="secondary" onClick={addBoxButton} variant="contained"
                        disableElevation>Add Box ROI</Button>&nbsp;&nbsp;
                <Button color="secondary" onClick={addCircleButton} variant="contained"
                        disableElevation>Add Circle ROI</Button>&nbsp;&nbsp;
                <Button color="secondary" onClick={addAzimButton} variant="contained"
                        disableElevation>Add Azimuthal ROI</Button>&nbsp;&nbsp;
                <Button color="primary" variant="contained" disableElevation
                        onClick={() => submit(roiStruct())}
                        disabled={pending || (boxErr !== undefined) || (circleErr !== undefined)}>Upload</Button>
            </Box>
        </Box>
        <UploadSnackbarView snackbar={snackbar}/>
    </Paper>
}

export default memo(ROI);
