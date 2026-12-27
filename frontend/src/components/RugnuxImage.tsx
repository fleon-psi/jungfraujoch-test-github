/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {useEffect, useRef, useState} from "react";
import {Box, Tooltip, Typography, useTheme} from "@mui/material";
import {TransformComponent, TransformWrapper} from "react-zoom-pan-pinch";
import {color_scale} from "../client";
import {authHeaders, noteResponse} from "../auth";

// The diffraction image the broker is on, as a square window of the live page: the last image of the buffer
// (or the last indexed one), with its spots, the beam centre and the resolution estimate drawn by the broker
// (`/image_buffer/image.jpeg`), fetched every two seconds while images come in. Wheel to zoom, drag to pan,
// nothing else on screen but three pills: which image, spots on or off, predictions on or off - shown only where
// the images carry them (overlays: a serial run's images after the pre-pass; a rotation run's images are
// analysed inside rugnux's passes, so the buffer's copies never get spots, predictions or the indexed mark).
// White with indigo by day, black with white by night.

type Props = { measuring: boolean, overlays: boolean };

const POLL_MS = 2000;

function Pill({on, label, tip, onClick}: { on: boolean, label: string, tip: string, onClick: () => void }) {
    return (
        <Tooltip title={tip} arrow>
            <Box component="button" type="button" onClick={onClick}
                 sx={{px: 1, height: 22, borderRadius: "11px", border: "1px solid", cursor: "pointer", fontFamily: "inherit",
                     fontSize: "0.7rem", fontWeight: 600, lineHeight: 1, whiteSpace: "nowrap",
                     borderColor: on ? "primary.main" : "divider", bgcolor: "background.paper",
                     color: on ? "primary.main" : "text.secondary", opacity: on ? 1 : 0.8}}>
                {label}
            </Box>
        </Tooltip>
    );
}

function RugnuxImage({measuring, overlays}: Props) {
    const dark = useTheme().palette.mode === "dark";
    const [indexed, setIndexed] = useState(false);
    const [spots, setSpots] = useState(true);
    const [predictions, setPredictions] = useState(false);
    const [url, setUrl] = useState<string>();
    const [missing, setMissing] = useState(false);
    const urlRef = useRef<string | undefined>(undefined);

    const query = `id=${overlays && indexed ? -2 : -1}&show_spots=${overlays && spots}&show_predictions=${overlays && predictions}&show_beam_center=true`
        + `&show_res_est=true&jpeg_quality=85&color=${dark ? color_scale.WB : color_scale.INDIGO}`;

    // One fetch per change of the query, then every POLL_MS while measuring; the object URL of the image on
    // screen is released as the next one replaces it, and on unmount.
    useEffect(() => {
        let alive = true;
        const fetchImage = () => fetch(`/image_buffer/image.jpeg?${query}`, {headers: authHeaders()})
            .then(r => { noteResponse(r); if (!r.ok) throw new Error(r.statusText); return r.blob(); })
            .then(blob => {
                if (!alive)
                    return;
                const next = URL.createObjectURL(blob);
                if (urlRef.current)
                    URL.revokeObjectURL(urlRef.current);
                urlRef.current = next;
                setUrl(next);
                setMissing(false);
            })
            .catch(() => { if (alive) setMissing(true); });
        fetchImage();
        const timer = measuring ? setInterval(fetchImage, POLL_MS) : undefined;
        return () => {
            alive = false;
            if (timer)
                clearInterval(timer);
        };
    }, [query, measuring]);
    useEffect(() => () => { if (urlRef.current) URL.revokeObjectURL(urlRef.current); }, []);

    return (
        <Box sx={{position: "relative", aspectRatio: "1", width: "100%", maxHeight: "100%", borderRadius: 1, overflow: "hidden",
            bgcolor: dark ? "#000" : "#fff", border: "1px solid", borderColor: "divider"}}>
            {url && !missing
                ? <TransformWrapper maxScale={24} wheel={{step: 0.15}}>
                    <TransformComponent wrapperStyle={{width: "100%", height: "100%"}} contentStyle={{width: "100%", height: "100%"}}>
                        <img src={url} alt="Diffraction image" draggable={false}
                             style={{width: "100%", height: "100%", objectFit: "contain", display: "block"}}/>
                    </TransformComponent>
                  </TransformWrapper>
                : <Typography sx={{position: "absolute", inset: 0, display: "flex", alignItems: "center", justifyContent: "center",
                    color: "text.disabled"}}>no image</Typography>}
            {overlays && <Box sx={{position: "absolute", left: 8, bottom: 8, display: "flex", gap: 0.5}}>
                <Pill on={indexed} label={indexed ? "indexed" : "last"} onClick={() => setIndexed(i => !i)}
                      tip={indexed ? "The last image that indexed; click for the last image" : "The last image; click for the last that indexed"}/>
                <Pill on={spots} label="spots" onClick={() => setSpots(s => !s)} tip="The spots found on the image"/>
                <Pill on={predictions} label="pred" onClick={() => setPredictions(p => !p)} tip="Where the lattice predicts reflections"/>
            </Box>}
        </Box>
    );
}

export default RugnuxImage;
