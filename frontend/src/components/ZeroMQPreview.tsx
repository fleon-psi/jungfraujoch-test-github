/*
 * SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {memo, useEffect, useState} from 'react';

import {FormControlLabel, Radio, RadioGroup} from "@mui/material";
import VisibilityOffIcon from "@mui/icons-material/VisibilityOff";
import NumberTextField from "./NumberTextField";
import {zeromq_preview_settings} from "../client";
import {putConfigZeromqPreviewMutation} from "../client/@tanstack/react-query.gen";
import _ from "lodash";
import FormControl from "@mui/material/FormControl";
import SettingsPanel from "./SettingsPanel";
import EmptyState from "./EmptyState";
import {useUpload} from "./useUpload";

type MyProps = {
   s?: zeromq_preview_settings
};

const default_zeromq_preview_settings : zeromq_preview_settings = {
    socket_address: "",
    enabled: true,
    period_ms: 1000
}

function ZeroMQPreview({s: serverS}: MyProps) {
    const [s, setS] = useState<zeromq_preview_settings>(default_zeromq_preview_settings);
    const [lastDownloadedS, setLastDownloadedS] = useState<zeromq_preview_settings>(default_zeromq_preview_settings);
    const [periodErr, setPeriodErr] = useState(false);
    const [downloadCounter, setDownloadCounter] = useState(0);
    const [freqChoice, setFreqChoice] = useState("custom");
    const [periodMs, setPeriodMs] = useState(default_zeromq_preview_settings.period_ms);
    const { submit, pending, snackbar } = useUpload(putConfigZeromqPreviewMutation());

    const update_freq = (choice: string) => {
        switch (choice) {
            case "custom":
                setS(prev => ({...prev, enabled: true, period_ms: periodMs}));
                setFreqChoice("custom");
                break;
            case "all":
                setS(prev => ({...prev, enabled: true, period_ms: 0}));
                setFreqChoice("all");
                break;
            default:
                setS(prev => ({...prev, enabled: false}));
                setFreqChoice("none");
                break;
        }
    };

    useEffect(() => {
        if ((serverS !== undefined) && !_.isEqual(serverS, lastDownloadedS)) {
            let x : number = periodMs;
            let choice : string = "none";
            if (serverS.enabled) {
                if (serverS.period_ms === 0)
                    choice = "all";
                else {
                    choice = "custom";
                    x = serverS.period_ms;
                }
            }

            setS(serverS);
            setLastDownloadedS(serverS);
            setDownloadCounter(c => c + 1);
            setPeriodErr(false);
            setFreqChoice(choice);
            setPeriodMs(x);
        }
        // eslint-disable-next-line react-hooks/exhaustive-deps
    }, [serverS]);

    const empty = () : boolean =>
        (s.socket_address === undefined) || (s.socket_address === "");

    const dirty = !_.isEqual(s, lastDownloadedS);

    return (
        <SettingsPanel title="ZeroMQ preview" dirty={dirty}
                       onUpload={() => submit(s)}
                       uploadDisabled={pending || ((freqChoice == "custom") && periodErr)}
                       snackbar={snackbar}>
                {empty()
                    ? <EmptyState icon={<VisibilityOffIcon fontSize="inherit"/>} text="No preview available"/>
                    : <div>{`ZeroMQ socket: ${s.socket_address}`}</div>}
            <FormControl>
                <RadioGroup
                    value={freqChoice}
                    onChange={(event) => {update_freq(event.target.value)}}
                >
                    <FormControlLabel value="none" control={<Radio />} label="None" />
                    <FormControlLabel value="all" control={<Radio />} label="All images" />
                    <FormControlLabel value="custom" control={<Radio />} label="Frequency" />
                </RadioGroup>
            </FormControl>
            <NumberTextField
                default={1000}
                start_val={periodMs}
                label={"Period"}
                min={0}
                units={"ms"}
                counter={downloadCounter}
                callback={(val: number, err: boolean) => {
                    setS(prev => ({...prev, period_ms: val}));
                    setPeriodErr(err);
                    setPeriodMs(val);
                }}
                disabled={freqChoice != "custom"}
                fullWidth/>
        </SettingsPanel>
    );
}

export default memo(ZeroMQPreview);
