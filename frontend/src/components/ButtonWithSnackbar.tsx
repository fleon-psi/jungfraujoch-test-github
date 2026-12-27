/*
 * SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {memo, SyntheticEvent, useState} from 'react';

import {
    Alert, SnackbarCloseReason
} from "@mui/material";
import Button from "@mui/material/Button";
import Snackbar from "@mui/material/Snackbar";
import { SxProps, Theme } from "@mui/material/styles";

type MyProps = {
    input?: string,
    disabled?: boolean,
    path: string,
    text: string,
    color?: "primary" | "secondary" | "inherit",
    variant?: "text" | "outlined" | "contained",
    sx?: SxProps<Theme>,
    method?: "GET" | "POST" | "PUT"
}

function ButtonWithSnackbar({input, disabled, path, text, color, variant, sx, method}: MyProps) {
    const [snackbarOpen, setSnackbarOpen] = useState(false);
    const [startSuccess, setStartSuccess] = useState(true);
    const [startError, setStartError] = useState<string>();

    const printError = (msg: string) => {
        setSnackbarOpen(true);
        setStartSuccess(false);
        setStartError(msg);
    };

    const handleResponse = (response : Response) => {
        if (response.ok) {
            setSnackbarOpen(true);
            setStartSuccess(true);
        } else {
            if (response.status == 404)
                printError("404: Service not found");
            else if (response.status == 400)
                printError("400: Input parsing or validation error");
            else if (response.status == 500) {
                response.text().then((val: string) => {
                    try {
                        printError(JSON.parse(val).msg);
                    } catch (e) {
                        printError("500: Unknown error");
                    }
                });
            }
        }
    };

    const startButton = () => {
        fetch(path, {
            method: (method === undefined) ? "POST" : method,
            body: input
        }).then(handleResponse);
    };

    const handleClose = (event?: SyntheticEvent | Event, reason?: SnackbarCloseReason) => {
        if (reason === 'clickaway') {
            return;
        }
        setSnackbarOpen(false);
    };

    return <>
        <Button
            color={color}
            onClick={startButton}
            variant={variant ?? "contained"}
            disableElevation
            disabled={disabled}
            sx={sx}
        >
            {text}
        </Button>
        <Snackbar open={snackbarOpen}
                  autoHideDuration={5000}
                  onClose={handleClose}
                  sx={{ bottom: { xs: 80 } }}>
            <Alert
                onClose={handleClose}
                severity={startSuccess ? "success" : "error"}
                variant="filled"
                sx={{ width: '100%' }}
            >
                {startSuccess ? "Ok!" : startError}
            </Alert>
        </Snackbar>
    </>
}

export default memo(ButtonWithSnackbar);
