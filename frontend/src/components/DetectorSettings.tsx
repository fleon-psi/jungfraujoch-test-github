/*
 * SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {ChangeEvent, memo, useEffect, useState} from 'react';

import {Box, Checkbox, Divider, FormControlLabel, FormGroup, Grid, List, ListItem, Stack, Switch, Tooltip} from "@mui/material";
import Paper from "@mui/material/Paper";
import FormControl from "@mui/material/FormControl";
import InputLabel from "@mui/material/InputLabel";
import Select, {SelectChangeEvent} from "@mui/material/Select";
import MenuItem from "@mui/material/MenuItem";
import {detector_settings, detector_timing} from "../client";
import {putConfigDetectorMutation} from "../client/@tanstack/react-query.gen";
import NumberTextField from "./NumberTextField";
import _ from "lodash";
import ButtonWithSnackbar from "./ButtonWithSnackbar";
import Button from "@mui/material/Button";
import {PanelTitle, UploadSnackbarView, sectionHeadingSx, panelHeaderSx} from "./SettingsPanel";
import {useUpload} from "./useUpload";

type MyProps = {
    s?: detector_settings
}

function extractDepthForSelection(input: detector_settings) : string {
    if (input.eiger_bit_depth === undefined)
        return 'a';
    else if (input.eiger_bit_depth === 16)
        return '16';
    else if (input.eiger_bit_depth === 32)
        return '32';
    else if (input.eiger_bit_depth === 8)
        return '8';
    else
        return "";
}

function DetectorSettings({s: serverS}: MyProps) {
    const [s, setS] = useState<detector_settings>({ frame_time_us: 1000 });
    const [lastDownloadedS, setLastDownloadedS] = useState<detector_settings>({ frame_time_us: 1000 });
    const [bitWidthSelection, setBitWidthSelection] = useState("a");
    const [storageCellListValue, setStorageCellListValue] = useState("1");
    const [timingModeListValue, setTimingModeListValue] = useState<detector_timing>(detector_timing.TRIGGER);
    const [frameTimeErr, setFrameTimeErr] = useState(false);
    const [countTimeErr, setCountTimeErr] = useState(false);
    const [storageCellDelayErr, setStorageCellDelayErr] = useState(false);
    const [detectorTriggerDelayErr, setDetectorTriggerDelayErr] = useState(false);
    const [internalFrameGeneratorImagesErr, setInternalFrameGeneratorImagesErr] = useState(false);
    const [pedestalG0FramesErr, setPedestalG0FramesErr] = useState(false);
    const [pedestalG1FramesErr, setPedestalG1FramesErr] = useState(false);
    const [pedestalG2FramesErr, setPedestalG2FramesErr] = useState(false);
    const [pedestalMinImageCountErr, setPedestalMinImageCountErr] = useState(false);
    const [eigerThresholdErr, setEigerThresholdErr] = useState(false);
    const [eigerThresholdKeVOld, setEigerThresholdKeVOld] = useState(6.0);
    const [downloadCounter, setDownloadCounter] = useState(0);
    const { submit, pending, snackbar } = useUpload(putConfigDetectorMutation());

    useEffect(() => {
        if ((serverS !== undefined) && !_.isEqual(serverS, lastDownloadedS)) {
            setDownloadCounter(c => c + 1);
            setS(serverS);
            setBitWidthSelection(extractDepthForSelection(serverS));
            setLastDownloadedS(serverS);
            setStorageCellListValue(String(serverS.jungfrau_storage_cell_count ?? "1"));
            setTimingModeListValue(serverS.timing ?? detector_timing.TRIGGER);
            setPedestalG0FramesErr(false);
            setPedestalG1FramesErr(false);
            setPedestalG2FramesErr(false);
            setPedestalMinImageCountErr(false);
            setStorageCellDelayErr(false);
            setDetectorTriggerDelayErr(false);
            setFrameTimeErr(false);
            setCountTimeErr(false);
            setInternalFrameGeneratorImagesErr(false);
            setEigerThresholdErr(false);
            setEigerThresholdKeVOld(6.0);
        }
        // eslint-disable-next-line react-hooks/exhaustive-deps
    }, [serverS]);

    const eigerThresholdToggle = (event: ChangeEvent<HTMLInputElement>) => {
        if (event.target.checked)
            setS(prev => ({...prev, eiger_threshold_keV: eigerThresholdKeVOld}));
        else
            setS(prev => ({...prev, eiger_threshold_keV: undefined}));
    };

    const countTimeToggle = (event: ChangeEvent<HTMLInputElement>) => {
        if (event.target.checked)
            setS(prev => ({...prev, count_time_us: prev.frame_time_us - 20}));
        else
            setS(prev => ({...prev, count_time_us: undefined}));
    };

    const internalFrameGeneratorToggle = (event: ChangeEvent<HTMLInputElement>) => {
        setS(prev => ({...prev, internal_frame_generator: event.target.checked}));
    };

    const useGainHG0Toggle = (event: ChangeEvent<HTMLInputElement>) => {
        setS(prev => ({...prev, jungfrau_use_gain_hg0: event.target.checked}));
    };

    const fixedGainG1Toggle = (event: ChangeEvent<HTMLInputElement>) => {
        setS(prev => ({...prev, jungfrau_fixed_gain_g1: event.target.checked}));
    };

    const handleBitWidthChange = (event: SelectChangeEvent) => {
        let val: detector_settings['eiger_bit_depth'] = undefined;

        if (event.target.value === "a")
            val = undefined;
        else if (event.target.value === "8")
            val = 8;
        else if (event.target.value === "16")
            val = 16;
        else if (event.target.value === "32")
            val = 32;

        setBitWidthSelection(event.target.value);
        setS(prev => ({...prev, eiger_bit_depth: val}));
    };

    const handleTimingChange = (event : SelectChangeEvent<detector_timing>) => {
        let d : detector_timing = detector_timing.TRIGGER;

        switch (event.target.value) {
            case "trigger":
                d = detector_timing.TRIGGER;
                break;
            case "auto":
                d = detector_timing.AUTO;
                break;
            case "burst":
                d = detector_timing.BURST;
                break;
            case "gated":
                d = detector_timing.GATED;
                break;
        }

        setTimingModeListValue(d);
        setS(prev => ({...prev, timing: d}));
    };

    const handleChange = (event : SelectChangeEvent<String>) => {
        setStorageCellListValue(String(event.target.value).toString());
        setS(prev => ({...prev, jungfrau_storage_cell_count: Number(event.target.value)}));
    };

    const dirty = !_.isEqual(s, lastDownloadedS);

    // Two responsive columns keep this large form wide-and-short instead of one
    // very tall centred strip: acquisition/timing on the left, JUNGFRAU + EIGER on
    // the right, with the title on top and the action buttons spanning the bottom.
    return <Paper sx={[{ width: '100%', overflow: 'hidden' }, sectionHeadingSx]}>
        <Box sx={panelHeaderSx}>
            <PanelTitle title="Detector settings" dirty={dirty}/>
        </Box>
        <Divider/>
        <Box sx={{ p: 3, textAlign: 'center' }}>
        <Grid container spacing={4}>
            <Grid item xs={12} md={6}>
                <Stack spacing={3} alignItems="center">
                    <NumberTextField start_val={s.frame_time_us}
                                     label={"Internal frame time"}
                                     units={"us"}
                                     min={450}
                                     fullWidth
                                     counter={downloadCounter}
                                     callback={(val: number, err: boolean) => {
                                         setFrameTimeErr(err);
                                         setS(prev => ({...prev, frame_time_us: val}));
                                     }}/>
                    <Box sx={{display: 'flex', justifyContent: 'center', alignItems: 'center', gap: 1}}>
                        <Switch onChange={countTimeToggle}
                                checked={s.count_time_us !== undefined}/>
                        <NumberTextField
                            start_val={s.count_time_us}
                            disabled={s.count_time_us === undefined}
                            label={"Count time"}
                            units={"us"}
                            min={0}
                            max={1980}
                            counter={downloadCounter}
                            callback={(val: number, err: boolean) => {
                                setCountTimeErr(err);
                                setS(prev => ({...prev, count_time_us: val}));
                            }}/>
                    </Box>
                    <Box sx={{display: 'flex', justifyContent: 'center', alignItems: 'center', gap: 1}}>
                        <NumberTextField start_val={s.detector_trigger_delay_ns}
                                         label={"Detector delay"}
                                         units={"ns"}
                                         default={0}
                                         min={0}
                                         counter={downloadCounter}
                                         callback={(val: number, err: boolean) => {
                                             setDetectorTriggerDelayErr(err);
                                             setS(prev => ({...prev, detector_trigger_delay_ns: val}));
                                         }}
                                         sx={{width: 120}}
                        />
                        <FormControl>
                            <InputLabel id="timing-select-label">Timing mode</InputLabel>
                            <Select
                                sx={{width: 120}}
                                labelId="timing-select-label"
                                id="timing-select"
                                value={timingModeListValue}
                                label="Storage cell count"
                                onChange={handleTimingChange}
                            >
                                <MenuItem value={"trigger"}>Trigger</MenuItem>
                                <MenuItem value={"auto"}>Auto</MenuItem>
                                <MenuItem value={"burst"}>Burst (EIGER)</MenuItem>
                                <MenuItem value={"gated"}>Gated (EIGER)</MenuItem>
                            </Select>
                        </FormControl>
                    </Box>
                    <Box sx={{ width: '100%' }}>
                        <b>Internal image generator (FPGA)</b>
                        <List>
                            <Tooltip title="Internal generator allows to test Jungfraujoch without having detector connected.">
                                <ListItem>
                                    <Checkbox onChange={internalFrameGeneratorToggle}
                                              checked={s.internal_frame_generator === true}/>
                                    <FormControl fullWidth>
                                        <NumberTextField start_val={s.internal_frame_generator_images}
                                                         label={"Images"}
                                                         min={1}
                                                         default={1}
                                                         max={128}
                                                         counter={downloadCounter}
                                                         callback={(val: number, err: boolean) => {
                                                             setInternalFrameGeneratorImagesErr(err);
                                                             setS(prev => ({...prev, internal_frame_generator_images: val}));
                                                         }}
                                                         disabled={!s.internal_frame_generator}
                                                         fullWidth/>
                                    </FormControl>
                                </ListItem>
                            </Tooltip>
                        </List>
                    </Box>
                    <b>EIGER settings</b>
                    <ListItem>
                        <Checkbox onChange={eigerThresholdToggle}
                                  checked={s.eiger_threshold_keV !== undefined}/>
                        <FormControl fullWidth>
                            <NumberTextField
                                default={eigerThresholdKeVOld}
                                start_val={s.eiger_threshold_keV}
                                label={"Energy threshold"}
                                min={1.0}
                                max={100.0}
                                units={"keV"}
                                float={true}
                                counter={downloadCounter}
                                callback={(val: number, err: boolean) => {
                                    if (!err)
                                        setEigerThresholdKeVOld(val);
                                    setEigerThresholdErr(err);
                                    setS(prev => ({...prev, eiger_threshold_keV: val}));
                                }}
                                disabled={s.eiger_threshold_keV === undefined}
                                />
                        </FormControl>&nbsp;
                        <FormControl>
                            <InputLabel id="demo-simple-select-label">Read-out</InputLabel>
                            <Select
                                labelId="demo-simple-select-label"
                                id="demo-simple-select"
                                label="Detector"
                                value={bitWidthSelection}
                                onChange={handleBitWidthChange}
                                sx={{minWidth:106}}
                            >
                                <MenuItem value={"a"}>Auto</MenuItem>
                                <MenuItem value={"8"}>8-bit</MenuItem>
                                <MenuItem value={"16"}>16-bit</MenuItem>
                                <MenuItem value={"32"}>32-bit</MenuItem>
                            </Select>
                        </FormControl>
                    </ListItem>
                </Stack>
            </Grid>

            <Grid item xs={12} md={6}>
                <Stack spacing={3} alignItems="center">
                    <Box>
                        <b>JUNGFRAU settings</b>
                        <FormGroup>
                            <FormControlLabel control={
                                <Checkbox onChange={useGainHG0Toggle} checked={s.jungfrau_use_gain_hg0 === true}/>
                            } label="HG0"/>
                            <FormControlLabel control={
                                <Checkbox onChange={fixedGainG1Toggle} checked={s.jungfrau_fixed_gain_g1 === true}/>
                            } label="Fixed G1"/>
                        </FormGroup>
                    </Box>
                    <Box sx={{display: 'flex', justifyContent: 'center', alignItems: 'center', gap: 1}}>
                        <FormControl>
                            <InputLabel id="demo-simple-select-label">Count</InputLabel>
                            <Select
                                sx={{width: 120}}
                                labelId="demo-simple-select-label"
                                id="demo-simple-select"
                                value={storageCellListValue}
                                label="Storage cell count"
                                onChange={handleChange}
                            >
                                <MenuItem value={"1"}>1</MenuItem>
                                <MenuItem value={"2"}>2</MenuItem>
                                <MenuItem value={"4"}>4</MenuItem>
                                <MenuItem value={"8"}>8</MenuItem>
                                <MenuItem value={"15"}>15</MenuItem>
                                <MenuItem value={"16"}>16</MenuItem>
                            </Select>
                        </FormControl>
                        <NumberTextField start_val={s.jungfrau_storage_cell_delay_ns}
                                         label={"Delay"}
                                         units={"ns"}
                                         min={2100}
                                         default={2100}
                                         counter={downloadCounter}
                                         sx={{ width: "140px" }}
                                         callback={(val: number, err: boolean) => {
                                             setStorageCellDelayErr(err);
                                             setS(prev => ({...prev, jungfrau_storage_cell_delay_ns: val}));
                                         }}
                                         disabled={storageCellListValue === "1"}
                                         fullWidth/>
                    </Box>
                    <b>JUNGFRAU Pedestal</b>
                    <Stack direction="row" spacing={1} justifyContent="center">
                        <NumberTextField start_val={s.jungfrau_pedestal_g0_frames}
                                         label={"G0"}
                                         min={0}
                                         default={2000}
                                         counter={downloadCounter}
                                         callback={(val: number, err: boolean) => {
                                             setPedestalG0FramesErr(err);
                                             setS(prev => ({...prev, jungfrau_pedestal_g0_frames: val}));
                                         }}
                                         sx={{width: "80px"}}/>
                        <NumberTextField start_val={s.jungfrau_pedestal_g1_frames}
                                         label={"G1"}
                                         min={0}
                                         default={300}
                                         counter={downloadCounter}
                                         callback={(val: number, err: boolean) => {
                                             setPedestalG1FramesErr(err);
                                             setS(prev => ({...prev, jungfrau_pedestal_g1_frames: val}));
                                         }}
                                         sx={{width: "80px"}}/>
                        <NumberTextField start_val={s.jungfrau_pedestal_g2_frames}
                                         label={"G2"}
                                         min={0}
                                         default={300}
                                         counter={downloadCounter}
                                         callback={(val: number, err: boolean) => {
                                             setPedestalG2FramesErr(err);
                                             setS(prev => ({...prev, jungfrau_pedestal_g2_frames: val}));
                                         }}
                                         sx={{width: "80px"}}/>
                    </Stack>
                    <NumberTextField start_val={s.jungfrau_pedestal_min_image_count}
                                     label={"Min. image count"}
                                     min={0}
                                     default={128}
                                     counter={downloadCounter}
                                     callback={(val: number, err: boolean) => {
                                         setPedestalMinImageCountErr(err);
                                         setS(prev => ({...prev, jungfrau_pedestal_min_image_count: val}));
                                     }}
                                     sx={{width: "120px"}}/>
                </Stack>
            </Grid>
        </Grid>

        <Box sx={{ mt: 4 }}>
            <Button color={dirty ? "warning" : "primary"} variant="contained" disableElevation
                    onClick={() => submit(s)}
                    disabled={pending
                        || countTimeErr
                        || frameTimeErr
                        || internalFrameGeneratorImagesErr
                        || detectorTriggerDelayErr
                        || storageCellDelayErr
                        || pedestalG0FramesErr
                        || pedestalG1FramesErr
                        || pedestalG2FramesErr
                        || pedestalMinImageCountErr}>Upload</Button>&nbsp;&nbsp;
            <ButtonWithSnackbar
                color={"primary"}
                path={"/deactivate"}
                text={"Deactivate"}
            />
        </Box>
        <UploadSnackbarView snackbar={snackbar}/>
        </Box>
    </Paper>
}

export default memo(DetectorSettings);
