/*
 * SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {memo, useEffect, useState} from 'react';

import {Checkbox, FormControlLabel, FormGroup, Select} from "@mui/material";
import {file_writer_format, file_writer_settings} from "../client";
import {putConfigFileWriterMutation} from "../client/@tanstack/react-query.gen";
import _ from "lodash";
import MenuItem from "@mui/material/MenuItem";
import InputLabel from "@mui/material/InputLabel";
import FormControl from "@mui/material/FormControl";
import SettingsPanel from "./SettingsPanel";
import {useUpload} from "./useUpload";

type MyProps = {
    s?: file_writer_settings
};

const default_file_writer_settings : file_writer_settings = {
    overwrite: false,
    format: file_writer_format.N_XMX_LEGACY
}

// Function to convert a string to an enum value
function stringToEnum(value: string): file_writer_format {
    const enumValue = Object.values(file_writer_format).find(
        (v) => v === value
    ) as file_writer_format;

    // If no match is found, default to file_writer_format.N_XMX_ONLY_DATA
    return enumValue || file_writer_format.N_XMX_ONLY_DATA;
}

function FileWriterSettings({s: serverS}: MyProps) {
    const [s, setS] = useState<file_writer_settings>(default_file_writer_settings);
    const [lastDownloadedS, setLastDownloadedS] = useState<file_writer_settings>(default_file_writer_settings);
    const { submit, pending, snackbar } = useUpload(putConfigFileWriterMutation());

    useEffect(() => {
        if ((serverS !== undefined) && !_.isEqual(serverS, lastDownloadedS)) {
            setS(serverS);
            setLastDownloadedS(serverS);
        }
        // eslint-disable-next-line react-hooks/exhaustive-deps
    }, [serverS]);

    const dirty = !_.isEqual(s, lastDownloadedS);

    return (
        <SettingsPanel title="File writer" dirty={dirty}
                       onUpload={() => submit(s)} uploadDisabled={pending} snackbar={snackbar}>
            <FormGroup>
                <FormControlLabel
                    control={
                        <Checkbox
                            checked={s.overwrite}
                            onChange={(event) => {
                                setS(prev => ({...prev, overwrite: event.target.checked}));
                            }}
                        />
                    }
                    label="Overwrite existing files"
                />
            </FormGroup>
            <FormControl sx = {{width: "80%"}}>
                <InputLabel id="file-format-label">File format</InputLabel>
                <Select
                    labelId="file-format-label"
                    label="File format"
                    value={s.format}
                    variant="outlined"
                    onChange={(event) => {
                        setS(prev => ({...prev, format: stringToEnum(event.target.value)}));
                    }}
                >
                    <MenuItem value={file_writer_format.N_XMX_LEGACY}>NXmx HDF5 master file with soft links (DECTRIS file writer compatibility)</MenuItem>
                    <MenuItem value={file_writer_format.N_XMX_VDS}>NXmx HDF5 master file with virtual datasets</MenuItem>
                    <MenuItem value={file_writer_format.N_XMX_INTEGRATED}>Single HDF5 file with data and metadata</MenuItem>
                    <MenuItem value={file_writer_format.N_XMX_ONLY_DATA}>No NXmx HDF5 master file (only data files)</MenuItem>
                    <MenuItem value={file_writer_format.NO_FILE_WRITTEN}>No files saved</MenuItem>
                </Select>
            </FormControl>
        </SettingsPanel>
    );
}

export default memo(FileWriterSettings);
