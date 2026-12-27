/*
 * SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {memo, useEffect, useState} from 'react';
import {Checkbox, FormControlLabel, Stack} from '@mui/material';
import _ from 'lodash';
import NumberTextField from './NumberTextField';
import { dark_mask_settings } from '../client';
import { putConfigDarkMaskMutation } from '../client/@tanstack/react-query.gen';
import SettingsPanel from './SettingsPanel';
import { useUpload } from './useUpload';

type MyProps = {
    s?: dark_mask_settings;
};

const default_dark_mask_settings: dark_mask_settings = {
    detector_threshold_keV: 4.0,
    frame_time_us: 1000,
    number_of_frames: 1000,
    max_allowed_pixel_count: 1,
    max_frames_with_signal: 10,
};

function DarkMaskSettings({s: serverS}: MyProps) {
    const [s, setS] = useState<dark_mask_settings>(default_dark_mask_settings);
    const [lastDownloadedS, setLastDownloadedS] = useState<dark_mask_settings>(default_dark_mask_settings);
    const [downloadCounter, setDownloadCounter] = useState(0);
    const [thresholdErr, setThresholdErr] = useState(false);
    const [frameTimeErr, setFrameTimeErr] = useState(false);
    const [numberOfFramesErr, setNumberOfFramesErr] = useState(false);
    const [numberOfFramesOld, setNumberOfFramesOld] = useState(1000);
    const [maxPixelCountErr, setMaxPixelCountErr] = useState(false);
    const [maxFramesWithSignalErr, setMaxFramesWithSignalErr] = useState(false);
    const { submit, pending, snackbar } = useUpload(putConfigDarkMaskMutation());

    useEffect(() => {
        if ((serverS !== undefined) && !_.isEqual(serverS, lastDownloadedS)) {
            setS(serverS);
            setLastDownloadedS(serverS);
            setDownloadCounter(c => c + 1);
            setThresholdErr(false);
            setFrameTimeErr(false);
            setNumberOfFramesErr(false);
            setNumberOfFramesOld(serverS.number_of_frames === 0 ? numberOfFramesOld : serverS.number_of_frames);
            setMaxPixelCountErr(false);
            setMaxFramesWithSignalErr(false);
        }
        // eslint-disable-next-line react-hooks/exhaustive-deps
    }, [serverS]);

    const hasError = () =>
        thresholdErr ||
        frameTimeErr ||
        numberOfFramesErr ||
        maxPixelCountErr ||
        maxFramesWithSignalErr;

    const dirty = !_.isEqual(s, lastDownloadedS);

    return (
        <SettingsPanel title="Dark mask" dirty={dirty}
                       onUpload={() => submit(s)} uploadDisabled={pending || hasError()} snackbar={snackbar}>
                <div>(DECTRIS detectors only)</div>

                <FormControlLabel
                    control={
                        <Checkbox
                            checked={s.number_of_frames !== 0}
                            onChange={(event) => {
                                setDownloadCounter(c => c + 1);
                                setNumberOfFramesErr(false);
                                if (!event.target.checked)
                                    setS(prev => ({...prev, number_of_frames: 0}));
                                else
                                    setS(prev => ({...prev, number_of_frames: numberOfFramesOld}));
                            }}
                        />
                    }
                    label="Enable dark data collection"
                />

                <Stack spacing={3} direction="row" sx={{ width: '80%' }}>

                    <NumberTextField
                        start_val={s.detector_threshold_keV}
                        label={'Detector threshold'}
                        units={'keV'}
                        float={true}
                        min={0.001}
                        default={4.0}
                        counter={downloadCounter}
                        disabled={s.number_of_frames === 0}
                        callback={(val: number, err: boolean) => {
                            setThresholdErr(err);
                            setS(prev => ({ ...prev, detector_threshold_keV: val }));
                        }}
                    />

                    <NumberTextField
                        start_val={s.frame_time_us / 1000.0}
                        label={'Frame time'}
                        units={'ms'}
                        float={false}
                        min={1}
                        max={1000}
                        default={10}
                        counter={downloadCounter}
                        disabled={s.number_of_frames === 0}
                        callback={(val: number, err: boolean) => {
                            setFrameTimeErr(err);
                            setS(prev => ({ ...prev, frame_time_us: val * 1000 }));
                        }}
                    />
                    <NumberTextField
                        start_val={s.number_of_frames}
                        label={'Number of frames'}
                        float={false}
                        min={1}
                        default={1000}
                        counter={downloadCounter}
                        disabled={s.number_of_frames === 0}
                        callback={(val: number, err: boolean) => {
                            if (!err)
                                setNumberOfFramesOld(val);
                            setNumberOfFramesErr(err);
                            setS(prev => ({...prev, number_of_frames: val}));
                        }}

                    />
                </Stack>
                <Stack spacing={3} direction="row" sx={{ width: '80%' }}>
                    <NumberTextField
                        start_val={s.max_allowed_pixel_count}
                        label={'Max allowed pixel count for valid pixel'}
                        float={false}
                        min={0}
                        default={1}
                        fullWidth={true}
                        disabled={s.number_of_frames === 0}
                        counter={downloadCounter}
                        callback={(val: number, err: boolean) => {
                            setMaxPixelCountErr(err);
                            setS(prev => ({ ...prev, max_allowed_pixel_count: val }));
                        }}
                    />

                    <NumberTextField
                        start_val={s.max_frames_with_signal}
                        label={'Max frames with invalid pixel'}
                        float={false}
                        min={0}
                        default={0}
                        fullWidth={true}
                        counter={downloadCounter}
                        disabled={s.number_of_frames === 0}
                        callback={(val: number, err: boolean) => {
                            setMaxFramesWithSignalErr(err);
                            setS(prev => ({ ...prev, max_frames_with_signal: val }));
                        }}
                    />
                </Stack>
        </SettingsPanel>
    );
}

export default memo(DarkMaskSettings);
