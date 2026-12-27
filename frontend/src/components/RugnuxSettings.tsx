/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {ChangeEvent, useEffect, useState} from 'react';

import {Button, FormControlLabel, Stack, Switch, Typography} from "@mui/material";
import UploadFileIcon from "@mui/icons-material/UploadFile";
import DeleteIcon from "@mui/icons-material/Delete";
import {useQuery, useQueryClient} from "@tanstack/react-query";
import {
    deleteConfigRugnuxModelMutation, getConfigRugnuxOptions, getConfigRugnuxQueryKey,
    putConfigRugnuxModelMutation, putConfigRugnuxMutation
} from "../client/@tanstack/react-query.gen";
import NumberTextField from "./NumberTextField";
import SettingsPanel, {UploadSnackbarView} from "./SettingsPanel";
import {useUpload} from "./useUpload";

const sizeText = (bytes?: number) =>
    bytes === undefined ? "" : bytes >= 1024 * 1024 ? `${(bytes / 1024 / 1024).toFixed(1)} MiB` : `${(bytes / 1024).toFixed(0)} KiB`;

// A switch with a line of help under its label
function OptionSwitch({label, help, checked, disabled, onChange}:
                          { label: string, help: string, checked: boolean, disabled: boolean, onChange: (v: boolean) => void }) {
    return (
        <FormControlLabel sx={{alignItems: "flex-start", mr: 0, "& .MuiSwitch-root": {mt: -0.75}}}
                          control={<Switch checked={checked} disabled={disabled} onChange={e => onChange(e.target.checked)}/>}
                          label={<>
                              <Typography>{label}</Typography>
                              <Typography variant="body2" color="text.secondary">{help}</Typography>
                          </>}/>
    );
}

// Rugnux live mode (enable, options, reserved CPUs) and the model used for MR, as two panels side by side.
function RugnuxSettings({measuring}: { measuring: boolean }) {
    const queryClient = useQueryClient();
    const {data: s} = useQuery({...getConfigRugnuxOptions(), refetchInterval: 2000});
    const refresh = {onSuccess: () => queryClient.invalidateQueries({queryKey: getConfigRugnuxQueryKey()})};

    const settings = useUpload({...putConfigRugnuxMutation(), ...refresh});
    const upload = useUpload({...putConfigRugnuxModelMutation(), ...refresh});
    const remove = useUpload({...deleteConfigRugnuxModelMutation(), ...refresh});

    const [enable, setEnable] = useState(false);
    const [refineSolvent, setRefineSolvent] = useState(false);
    const [forceStill, setForceStill] = useState(false);
    const [cpus, setCpus] = useState(4);
    const [cpusError, setCpusError] = useState(false);
    const [deadline, setDeadline] = useState(0);
    const [deadlineError, setDeadlineError] = useState(false);
    const [downsample, setDownsample] = useState(1);
    const [downsampleError, setDownsampleError] = useState(false);
    const [prepassImages, setPrepassImages] = useState(1000);
    const [prepassImagesError, setPrepassImagesError] = useState(false);
    const [counter, setCounter] = useState(0);
    const [file, setFile] = useState<File>();

    useEffect(() => {
        if (s !== undefined) {
            setEnable(s.enable);
            setRefineSolvent(s.refine_solvent);
            setForceStill(s.force_still);
            setCpus(s.reserved_cpus);
            setDeadline(s.deadline_s ?? 0);
            setDownsample(s.stills_downsample ?? 1);
            setPrepassImages(s.stills_prepass_images ?? 1000);
            setCounter(c => c + 1);
        }
    }, [s?.enable, s?.refine_solvent, s?.force_still, s?.reserved_cpus, s?.deadline_s, s?.stills_downsample, s?.stills_prepass_images]);

    const dirty = s !== undefined && (enable !== s.enable || refineSolvent !== s.refine_solvent
        || forceStill !== s.force_still || cpus !== s.reserved_cpus || deadline !== (s.deadline_s ?? 0)
        || downsample !== (s.stills_downsample ?? 1) || prepassImages !== (s.stills_prepass_images ?? 1000));

    return (
        <Stack direction={{xs: "column", md: "row"}} spacing={2} alignItems="stretch">
            <SettingsPanel title="Live processing" dirty={dirty} spacing={2}
                           onUpload={() => settings.submit({enable, refine_solvent: refineSolvent, force_still: forceStill,
                               reserved_cpus: cpus, deadline_s: deadline, stills_downsample: downsample,
                               stills_prepass_images: prepassImages})}
                           uploadDisabled={measuring || cpusError || deadlineError || downsampleError || prepassImagesError
                               || settings.pending}
                           snackbar={settings.snackbar}>
                <Stack spacing={1.5} alignItems="flex-start" sx={{textAlign: "left"}}>
                    <FormControlLabel label="Process collections with rugnux live"
                                      control={<Switch checked={enable} disabled={measuring}
                                                       onChange={e => setEnable(e.target.checked)}/>}/>
                    <OptionSwitch label="Refine solvent" checked={refineSolvent} disabled={measuring} onChange={setRefineSolvent}
                                  help="With a model: waters added and removed, waters and ions relabelled in refinement"/>
                    <OptionSwitch label="Process rotation as stills" checked={forceStill} disabled={measuring}
                                  onChange={setForceStill}
                                  help="Rotation collections go the serial way: pre-pass, per-image analysis, stills merge"/>
                </Stack>
                <NumberTextField label="Reserved CPU threads" start_val={cpus} min={0} max={512}
                                 counter={counter} disabled={measuring}
                                 callback={(v, err) => { setCpus(v); setCpusError(err); }}/>
                <NumberTextField label="Cut the analysis this long after the last image (0 = never)" units="s"
                                 start_val={deadline} min={0} float decimals={1} counter={counter} disabled={measuring}
                                 sx={{width: "100%"}} callback={(v, err) => { setDeadline(v); setDeadlineError(err); }}/>
                <NumberTextField label="Serial: analyse 1 of this many images (1 = all)" start_val={downsample} min={1}
                                 max={1000000} counter={counter} disabled={measuring} sx={{width: "100%"}}
                                 callback={(v, err) => { setDownsample(v); setDownsampleError(err); }}/>
                <NumberTextField label="Serial: pre-pass on the first this many images" start_val={prepassImages}
                                 min={100} max={20000} counter={counter} disabled={measuring} sx={{width: "100%"}}
                                 callback={(v, err) => { setPrepassImages(v); setPrepassImagesError(err); }}/>
            </SettingsPanel>

            <SettingsPanel title="Model for molecular replacement" spacing={2}>
                <Typography sx={{fontWeight: 600}}>
                    {s?.model_loaded ? `Model loaded · ${sizeText(s.model_size_bytes)}` : "No model loaded"}
                </Typography>
                <Typography variant="body2" color="text.secondary">
                    PDB or mmCIF, optionally gzipped, up to 64 MiB. Kept until removed.
                </Typography>
                <Stack direction="row" spacing={1} alignItems="center">
                    <Button component="label" variant="outlined" startIcon={<UploadFileIcon/>} disabled={measuring}>
                        {file ? file.name : "Choose file"}
                        <input hidden type="file" accept=".pdb,.cif,.ent,.gz"
                               onChange={(e: ChangeEvent<HTMLInputElement>) => setFile(e.target.files?.[0])}/>
                    </Button>
                    <Button variant="contained" disableElevation disabled={!file || measuring || upload.pending}
                            onClick={() => file && upload.submit(file)}>
                        Upload
                    </Button>
                    <Button color="error" startIcon={<DeleteIcon/>}
                            disabled={!s?.model_loaded || measuring || remove.pending}
                            onClick={() => remove.submit(undefined)}>
                        Remove
                    </Button>
                </Stack>
                <UploadSnackbarView snackbar={upload.snackbar}/>
                <UploadSnackbarView snackbar={remove.snackbar}/>
            </SettingsPanel>
        </Stack>
    );
}

export default RugnuxSettings;
