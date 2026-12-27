/*
 * SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {memo, useEffect, useState} from 'react';

import {Stack, Typography, FormControlLabel, Checkbox} from "@mui/material";
import FormControl from "@mui/material/FormControl";
import InputLabel from "@mui/material/InputLabel";
import Select, {SelectChangeEvent} from "@mui/material/Select";
import MenuItem from "@mui/material/MenuItem";
import {broker_status, geom_refinement_algorithm, indexing_algorithm, indexing_settings} from "../client";
import {putConfigIndexingMutation} from "../client/@tanstack/react-query.gen";
import NumberTextField from "./NumberTextField";
import _ from "lodash";
import SettingsPanel from "./SettingsPanel";
import {useUpload} from "./useUpload";

type MyProps = {
    s?: indexing_settings
    status?: broker_status
}

const default_indexing_settings: indexing_settings = {
    algorithm: indexing_algorithm.FFBIDX,
    geom_refinement_algorithm: geom_refinement_algorithm.NONE,
    fft_high_resolution_A: 2.0,
    fft_max_unit_cell_A: 250.0,
    fft_min_unit_cell_A: 10.0,
    fft_num_vectors: 16384,
    tolerance: 0.1,
    thread_count: 4,
    unit_cell_dist_tolerance: 0.05,
    viable_cell_min_spots: 9,
    index_ice_rings: false,
    blocking: false
};

function IndexingSettings({s: serverS, status}: MyProps) {
    const [s, setS] = useState<indexing_settings>(default_indexing_settings);
    const [lastDownloadedS, setLastDownloadedS] = useState<indexing_settings>(default_indexing_settings);
    const [downloadCounter, setDownloadCounter] = useState(0);
    const [viableCellMinSpotsError, setViableCellMinSpotsError] = useState(false);
    const [fftHighResolutionAError, setFftHighResolutionAError] = useState(false);
    const [fftMaxUnitCellAError, setFftMaxUnitCellAError] = useState(false);
    const [fftMinUnitCellAError, setFftMinUnitCellAError] = useState(false);
    const [fftNumVectorsError, setFftNumVectorsError] = useState(false);
    const [toleranceError, setToleranceError] = useState(false);
    const [threadCountError, setThreadCountError] = useState(false);
    const [unitCellDistToleranceError, setUnitCellDistToleranceError] = useState(false);
    const { submit, pending, snackbar } = useUpload(putConfigIndexingMutation());

    useEffect(() => {
        if ((serverS !== undefined) && !_.isEqual(serverS, lastDownloadedS)) {
            setS(serverS);
            setLastDownloadedS(serverS);
            setFftHighResolutionAError(false);
            setFftMaxUnitCellAError(false);
            setFftMinUnitCellAError(false);
            setFftNumVectorsError(false);
            setToleranceError(false);
            setThreadCountError(false);
            setUnitCellDistToleranceError(false);
            setViableCellMinSpotsError(false);
            setDownloadCounter(c => c + 1);
        }
        // eslint-disable-next-line react-hooks/exhaustive-deps
    }, [serverS]);

    const handleAlgorithmChange = (event: SelectChangeEvent) => {
        setS(prev => ({...prev, algorithm: event.target.value as indexing_algorithm}));
    };

    const handleRefinementAlgorithmChange = (event: SelectChangeEvent) => {
        setS(prev => ({...prev, geom_refinement_algorithm: event.target.value as geom_refinement_algorithm}));
    };

    const isError = () =>
        toleranceError
        || fftHighResolutionAError
        || fftMinUnitCellAError
        || fftMaxUnitCellAError
        || fftNumVectorsError
        || threadCountError
        || unitCellDistToleranceError
        || viableCellMinSpotsError;

    const dirty = !_.isEqual(s, lastDownloadedS);

    return (
        <SettingsPanel title="Indexing" dirty={dirty}
                       onUpload={() => submit(s)} uploadDisabled={pending || isError()} snackbar={snackbar}>

            <b>Algorithm</b>
                <FormControl sx = {{width: "80%"}}>
                    <InputLabel id="demo-simple-select-label">Algorithm</InputLabel>
                    <Select
                        labelId="demo-simple-select-label"
                        id="demo-simple-select"
                        label="Algorithm"
                        value={s.algorithm}
                        onChange={handleAlgorithmChange}
                    >
                        <MenuItem value={indexing_algorithm.FFBIDX}>FFBIDX (known unit cell) - GPU, or CPU without one</MenuItem>
                        <MenuItem value={indexing_algorithm.FFT}>FFT (guess unit cell) - GPU</MenuItem>
                        <MenuItem value={indexing_algorithm.FFTW}>FFT (guess unit cell) - CPU with FFTW library</MenuItem>
                        <MenuItem value={indexing_algorithm.AUTO}>Auto (FFBIDX if unit cell provided, FFT otherwise)</MenuItem>
                        <MenuItem value={indexing_algorithm.NONE}>No indexing</MenuItem>
                    </Select>
                </FormControl>
            <Stack spacing={2} direction="row" sx={{width: '80%'}}>
            <NumberTextField start_val={s.tolerance}
                             label={"HKL tol."}
                             float={true}
                             min={0}
                             default={0.5}
                             counter={downloadCounter}
                             callback={(val: number, err: boolean) => {
                                 setToleranceError(err);
                                 setS(prev => ({...prev, tolerance: val}));
                             }}/>
            <NumberTextField start_val={s.unit_cell_dist_tolerance * 100.0}
                             label={"UC dist. tol."}
                             float={true}
                             min={0.1}
                             default={5.0}
                             max={20.0}
                             units={"%"}
                             counter={downloadCounter}
                             callback={(val: number, err: boolean) => {
                                 setToleranceError(err);
                                 setS(prev => ({...prev, unit_cell_dist_tolerance: val / 100.0}));
                             }}/>
                <NumberTextField start_val={s.viable_cell_min_spots}
                                 label={"Min spots "}
                                 float={false}
                                 min={5}
                                 default={10}
                                 max={1000}
                                 counter={downloadCounter}
                                 callback={(val: number, err: boolean) => {
                                     setViableCellMinSpotsError(err);
                                     setS(prev => ({...prev, viable_cell_min_spots: val}));
                                 }}/></Stack>&nbsp;
            <FormControl sx = {{width: "80%"}}>
                <InputLabel>Geometry refinement</InputLabel>
                <Select
                    label="Refinement algorithm"
                    value={s.geom_refinement_algorithm}
                    onChange={handleRefinementAlgorithmChange}
                >
                    <MenuItem value={geom_refinement_algorithm.NONE}>No refinement</MenuItem>
                    <MenuItem value={geom_refinement_algorithm.ORIENTATION_ONLY}>Lattice orientation</MenuItem>
                    <MenuItem value={geom_refinement_algorithm.BEAM_CENTER}>Beam center, lattice orientation and dimensions</MenuItem>
                    <MenuItem value={geom_refinement_algorithm.FLEX}>Flex (best per-image refinement)</MenuItem>
                </Select>
            </FormControl>
            <FormControlLabel
                control={
                    <Checkbox
                        checked={s.index_ice_rings}
                        onChange={(event) => {
                            setS(prev => ({...prev, index_ice_rings: event.target.checked}));
                        }}
                    />
                }
                label="Index ice rings"
            />
            <FormControlLabel
                control={
                    <Checkbox
                        checked={s.blocking}
                        onChange={(event) => {
                            setS(prev => ({...prev, blocking: event.target.checked}));
                        }}
                    />
                }
                label="Blocking thread pool"
            />
            <b>FFT indexing settings</b>
            <Stack spacing={2} direction="row" sx={{width: '80%'}}>
                <NumberTextField start_val={s.fft_min_unit_cell_A}
                                 label={"Min Unit cell"}
                                 float={true}
                                 units={"Å"}
                                 min={1.0}
                                 max={40.0}
                                 default={10.0}
                                 counter={downloadCounter}
                                 callback={(val: number, err: boolean) => {
                                     setFftMinUnitCellAError(err);
                                     setS(prev => ({...prev, fft_min_unit_cell_A: val}));
                                 }}/>&nbsp;
                <NumberTextField start_val={s.fft_max_unit_cell_A}
                                 label={"Max Unit cell"}
                                 float={true}
                                 units={"Å"}
                                 min={50.0}
                                 max={400.0}
                                 default={250.0}
                                  counter={downloadCounter}
                                 callback={(val: number, err: boolean) => {
                                     setFftMaxUnitCellAError(err);
                                     setS(prev => ({...prev, fft_max_unit_cell_A: val}));
                                 }}/>&nbsp;

                <NumberTextField start_val={s.fft_high_resolution_A}
                                 label={"High res."}
                                 float={true}
                                 units={"Å"}
                                 min={0.5}
                                 max={6.0}
                                 default={2.0}
                                 counter={downloadCounter}
                                 callback={(val: number, err: boolean) => {
                                     setFftHighResolutionAError(err);
                                     setS(prev => ({...prev, fft_high_resolution_A: val}));
                                 }}/>&nbsp;
            </Stack>
            <NumberTextField start_val={s.fft_num_vectors}
                             label={"# vectors"}
                             float={false}
                             min={128}
                             default={16384}
                             counter={downloadCounter}
                             callback={(val: number, err: boolean) => {
                                 setFftNumVectorsError(err);
                                 setS(prev => ({...prev, fft_num_vectors: val}));
                             }}
                             sx={{width: '80%'}}/>&nbsp;
            <b>Computing resources</b>
            <Typography> GPU count:  {status !== undefined ? status.gpu_count : "N/A"}</Typography>

             <NumberTextField start_val={s.thread_count}
                             label={"CPU Thread count"}
                             float={false}
                             min={1}
                             max={64}
                             default={s.thread_count}
                             counter={downloadCounter}
                             callback={(val: number, err: boolean) => {
                                 setThreadCountError(err);
                                 setS(prev => ({...prev, thread_count: val}));
                             }}
                             sx={{width: '80%'}}/>

        </SettingsPanel>
    );
}

export default memo(IndexingSettings);
