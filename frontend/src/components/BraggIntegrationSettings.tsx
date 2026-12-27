/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {memo, useEffect, useState} from 'react';

import FormControl from "@mui/material/FormControl";
import InputLabel from "@mui/material/InputLabel";
import Select, {SelectChangeEvent} from "@mui/material/Select";
import MenuItem from "@mui/material/MenuItem";
import {bragg_integration_settings, integration_model} from "../client";
import {putConfigBraggIntegrationMutation} from "../client/@tanstack/react-query.gen";
import _ from "lodash";
import NumberTextField from "./NumberTextField";
import SettingsPanel from "./SettingsPanel";
import {useUpload} from "./useUpload";

type MyProps = {
    s?: bragg_integration_settings
}

const DEFAULT_MAX_HKL = 100;

const default_bragg_integration_settings: bragg_integration_settings = {
    integration_model: integration_model.PROFILE_GAUSSIAN,
    max_hkl: DEFAULT_MAX_HKL
};

function BraggIntegrationSettings({s: serverS}: MyProps) {
    const [s, setS] = useState<bragg_integration_settings>(default_bragg_integration_settings);
    const [lastDownloadedS, setLastDownloadedS] = useState<bragg_integration_settings>(default_bragg_integration_settings);
    const [downloadCounter, setDownloadCounter] = useState(0);
    const [maxHklError, setMaxHklError] = useState(false);
    const {submit, pending, snackbar} = useUpload(putConfigBraggIntegrationMutation());

    useEffect(() => {
        if ((serverS !== undefined) && !_.isEqual(serverS, lastDownloadedS)) {
            setS(serverS);
            setLastDownloadedS(serverS);
            setDownloadCounter(c => c + 1);
        }
        // eslint-disable-next-line react-hooks/exhaustive-deps
    }, [serverS]);

    const handleModelChange = (event: SelectChangeEvent) => {
        setS(prev => ({...prev, integration_model: event.target.value as integration_model}));
    };

    const dirty = !_.isEqual(s, lastDownloadedS);

    return (
        <SettingsPanel title="Integration" dirty={dirty}
                       onUpload={() => submit(s)} uploadDisabled={pending || maxHklError} snackbar={snackbar}>
            <b>Integration model</b>
            <FormControl sx={{width: "80%"}}>
                <InputLabel>Integration model</InputLabel>
                <Select
                    label="Integration model"
                    value={s.integration_model}
                    onChange={handleModelChange}
                >
                    <MenuItem value={integration_model.PROFILE_GAUSSIAN}>Profile fit - Gaussian (default, most accurate)</MenuItem>
                    <MenuItem value={integration_model.PROFILE_EMPIRICAL}>Profile fit - empirical per-shell profile</MenuItem>
                    <MenuItem value={integration_model.BOX_SUM}>Box summation (simpler, faster)</MenuItem>
                </Select>
            </FormControl>

            <b>Prediction range</b>
            <FormControl sx={{width: "80%"}}>
                <NumberTextField
                    default={DEFAULT_MAX_HKL}
                    start_val={s.max_hkl}
                    label={"Maximum |h|, |k|, |l|"}
                    min={1}
                    max={511}
                    counter={downloadCounter}
                    callback={(val: number, err: boolean) => {
                        setS(prev => ({...prev, max_hkl: val}));
                        setMaxHklError(err);
                    }}
                    fullWidth/>
            </FormControl>
            Reflections beyond this index are never predicted, so an axis is truncated once its length
            divided by the resolution limit exceeds it. The cost grows as the cube, per image - raise it
            only for a long cell.
        </SettingsPanel>
    );
}

export default memo(BraggIntegrationSettings);
