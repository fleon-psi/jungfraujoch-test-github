/*
 * SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {memo, ReactNode} from 'react';

import {broker_status} from "../client";
import {Alert, AlertColor} from "@mui/material";
import {useQuery} from "@tanstack/react-query";
import {getConfigRugnuxOptions, getRugnuxStatusOptions} from "../client/@tanstack/react-query.gen";

type MyProps = {
    s?: broker_status
}

function severity(input?: broker_status['message_severity']) : AlertColor {
    if (input === undefined)
        return "error";

    switch (input) {
        case 'info':
            return "info";
        case 'warning':
            return "warning";
        case 'error':
            return "error";
        case 'success':
            return "success";
    }
}

function alert(input: AlertColor, message: string) : ReactNode {
    return <Alert severity={input}>{message}</Alert>
}

// The broker messages that report on a collection (rather than on a calibration or a configuration).
const COLLECTION_MESSAGE = /measuring|data collection|stream receiver/i;

function ErrorMessage({s}: MyProps) {
    // The broker's message is about the collection; with rugnux live on, its analysis of the same
    // collection runs on after it and can fail where the collection did not, so it is named alongside.
    const {data: rugnuxSettings} = useQuery(getConfigRugnuxOptions());
    const {data: rugnux} = useQuery({
        ...getRugnuxStatusOptions(),
        refetchInterval: 1000,
        enabled: rugnuxSettings?.enable === true,
    });

    if (s === undefined)
        return alert("error", "Not connected to Jungfraujoch instance; check if jfjoch_broker is running");

    if (s.message === undefined)
        return alert("info", "");

    if (rugnuxSettings?.enable === true && rugnux !== undefined && rugnux.state !== 'Idle'
        && COLLECTION_MESSAGE.test(s.message)) {
        const failed = rugnux.state === 'Failed';
        const sev = failed && s.message_severity === 'success' ? "warning" : severity(s.message_severity);
        return alert(sev, `${s.message} · rugnux analysis: ${rugnux.state.toLowerCase()}`);
    }

    return alert(severity(s.message_severity), s.message);
}

export default memo(ErrorMessage);
