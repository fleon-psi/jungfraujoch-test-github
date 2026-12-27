/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import { memo, useEffect, useMemo, useRef, useState } from "react";
import {
    Box, Button, CircularProgress, MenuItem, Paper, Select, Stack, TextField, Typography,
} from "@mui/material";
import { TransformComponent, TransformWrapper } from "react-zoom-pan-pinch";
import { decodeTiff, DecodedImage } from "./tiffDecode";

// ---- Mask (bit-wise) semantics — mirrors common/PixelMask.h --------------------
const MASK_BITS: [number, string][] = [
    [0, "Module gap"], [1, "Error"], [4, "Noisy"], [8, "User mask"],
    [30, "Module edge"], [31, "Chip gap"],
];

function decodeMaskBits(v: number): string[] {
    const labels: string[] = [];
    let rest = v >>> 0;
    for (const [bit, name] of MASK_BITS) {
        if (rest & (1 << bit)) { labels.push(name); rest &= ~(1 << bit); }
    }
    for (let b = 0; b < 32; b++) if (rest & (1 << b)) labels.push(`bit ${b}`);
    return labels;
}

// A qualitative palette for the distinct mask values actually present. Good (0)
// pixels are drawn light so masked pixels stand out.
const GOOD = [225, 226, 232];
const OTHER = [120, 120, 120];
const MASK_PALETTE = [
    [230, 25, 75], [60, 180, 75], [67, 99, 216], [245, 130, 49], [145, 30, 180],
    [66, 212, 244], [240, 50, 230], [191, 239, 69], [70, 153, 144], [154, 99, 36],
    [0, 128, 128], [128, 0, 0],
];

// ---- Continuous colormaps for value images (pedestal) --------------------------
type Stop = [number, number, number, number];
const CMAPS: Record<string, Stop[]> = {
    Grayscale: [[0, 0, 0, 0], [1, 255, 255, 255]],
    Viridis: [[0, 68, 1, 84], [0.25, 59, 82, 139], [0.5, 33, 145, 140], [0.75, 94, 201, 98], [1, 253, 231, 37]],
    Heat: [[0, 0, 0, 0], [0.33, 178, 0, 0], [0.66, 255, 178, 0], [1, 255, 255, 255]],
};

function sampleCmap(stops: Stop[], t: number): [number, number, number] {
    const x = Math.max(0, Math.min(1, t));
    for (let i = 1; i < stops.length; i++) {
        if (x <= stops[i][0]) {
            const [t0, r0, g0, b0] = stops[i - 1];
            const [t1, r1, g1, b1] = stops[i];
            const f = t1 === t0 ? 0 : (x - t0) / (t1 - t0);
            return [r0 + (r1 - r0) * f, g0 + (g1 - g0) * f, b0 + (b1 - b0) * f];
        }
    }
    const last = stops[stops.length - 1];
    return [last[1], last[2], last[3]];
}

function cssRgb(c: number[]) { return `rgb(${c[0]},${c[1]},${c[2]})`; }

type MaskLegend = { color: number[]; value: number; count: number; labels: string[] }[];

type MyProps = {
    /** Endpoint to fetch the TIFF from (may carry query params). */
    url: string;
    /** `mask` = discrete bit-flag colours + legend; `value` = colormap + adjustable bounds. */
    variant: "mask" | "value";
    /** Height of the image viewport in px. */
    height?: number;
};

function TiffImageViewer({ url, variant, height = 460 }: MyProps) {
    const canvasRef = useRef<HTMLCanvasElement>(null);
    const [img, setImg] = useState<DecodedImage | null>(null);
    const [loading, setLoading] = useState(false);
    const [error, setError] = useState<string | null>(null);
    const [range, setRange] = useState<[number, number]>([0, 1]);   // data min/max
    const [lo, setLo] = useState(0);
    const [hi, setHi] = useState(1);
    const [cmapName, setCmapName] = useState("Viridis");
    const [legend, setLegend] = useState<MaskLegend | null>(null);
    const [hover, setHover] = useState<{ x: number; y: number; v: number } | null>(null);

    const load = () => {
        setLoading(true); setError(null); setHover(null);
        fetch(url, { method: "GET" })
            .then((r) => {
                if (r.status === 404) throw new Error("No data available yet.");
                if (!r.ok) throw new Error(`Request failed (${r.status}).`);
                return r.arrayBuffer();
            })
            .then((buf) => {
                const decoded = decodeTiff(buf);
                if (variant === "value") {
                    let mn = Infinity, mx = -Infinity;
                    for (let i = 0; i < decoded.data.length; i++) {
                        const v = decoded.data[i];
                        if (!Number.isFinite(v)) continue;
                        if (v < mn) mn = v; if (v > mx) mx = v;
                    }
                    if (!Number.isFinite(mn)) { mn = 0; mx = 1; }
                    setRange([mn, mx]); setLo(mn); setHi(mx); setLegend(null);
                } else {
                    const counts = new Map<number, number>();
                    for (let i = 0; i < decoded.data.length; i++) {
                        const v = decoded.data[i] >>> 0;
                        if (v !== 0) counts.set(v, (counts.get(v) ?? 0) + 1);
                    }
                    const sorted = [...counts.entries()].sort((a, b) => b[1] - a[1]);
                    setLegend(sorted.map(([value, count], i) => ({
                        value, count, labels: decodeMaskBits(value),
                        color: i < MASK_PALETTE.length ? MASK_PALETTE[i] : OTHER,
                    })));
                }
                setImg(decoded);
            })
            .catch((e) => { setError(e.message ?? "Failed to load image."); setImg(null); })
            .finally(() => setLoading(false));
    };

    const colorByValue = useMemo(() => {
        if (!legend) return new Map<number, number[]>();
        return new Map(legend.map((e) => [e.value, e.color]));
    }, [legend]);

    // Repaint whenever the image, colour bounds or colormap change.
    useEffect(() => {
        const canvas = canvasRef.current;
        if (!canvas || !img) return;
        canvas.width = img.width; canvas.height = img.height;
        const ctx = canvas.getContext("2d");
        if (!ctx) return;
        const out = ctx.createImageData(img.width, img.height);
        const px = out.data;
        const data = img.data;

        if (variant === "value") {
            const stops = CMAPS[cmapName] ?? CMAPS.Viridis;
            const span = hi - lo > 0 ? hi - lo : 1;  // guard zero/negative (e.g. Min>Max or a cleared field)
            for (let i = 0; i < data.length; i++) {
                const v = data[i];
                const j = i * 4;
                if (!Number.isFinite(v)) { px[j] = px[j + 1] = px[j + 2] = 60; px[j + 3] = 255; continue; }
                const [r, g, b] = sampleCmap(stops, (v - lo) / span);
                px[j] = r; px[j + 1] = g; px[j + 2] = b; px[j + 3] = 255;
            }
        } else {
            for (let i = 0; i < data.length; i++) {
                const v = data[i] >>> 0;
                const c = v === 0 ? GOOD : (colorByValue.get(v) ?? OTHER);
                const j = i * 4;
                px[j] = c[0]; px[j + 1] = c[1]; px[j + 2] = c[2]; px[j + 3] = 255;
            }
        }
        ctx.putImageData(out, 0, 0);
    }, [img, lo, hi, cmapName, variant, colorByValue]);

    // Rect-based hover so the pixel lookup is correct at any zoom/pan level.
    const onMove = (e: React.MouseEvent<HTMLCanvasElement>) => {
        const canvas = canvasRef.current;
        if (!canvas || !img) return;
        const rect = canvas.getBoundingClientRect();
        const x = Math.floor((e.clientX - rect.left) / rect.width * img.width);
        const y = Math.floor((e.clientY - rect.top) / rect.height * img.height);
        if (x < 0 || y < 0 || x >= img.width || y >= img.height) { setHover(null); return; }
        setHover({ x, y, v: img.data[y * img.width + x] });
    };

    const hoverText = () => {
        if (!hover) return " ";
        if (variant === "mask") {
            const flags = hover.v === 0 ? "good" : decodeMaskBits(hover.v).join(", ");
            return `x ${hover.x}, y ${hover.y}  —  ${hover.v >>> 0}  (${flags})`;
        }
        return `x ${hover.x}, y ${hover.y}  —  ${hover.v}`;
    };

    return (
        <Box sx={{ width: "100%" }}>
            <Stack direction="row" spacing={2} alignItems="center" flexWrap="wrap" useFlexGap>
                <Button variant="contained" disableElevation onClick={load} disabled={loading}>
                    {img ? "Reload" : "Load"}
                </Button>
                {loading && <CircularProgress size={20} />}
                {img && (
                    <Typography variant="body2" color="text.secondary">
                        {img.width} × {img.height}
                    </Typography>
                )}
                {img && variant === "value" && (
                    <>
                        <TextField label="Min" type="number" size="small" value={lo}
                                   onChange={(e) => setLo(Number(e.target.value))} sx={{ width: 110 }} />
                        <TextField label="Max" type="number" size="small" value={hi}
                                   onChange={(e) => setHi(Number(e.target.value))} sx={{ width: 110 }} />
                        <Button size="small" onClick={() => { setLo(range[0]); setHi(range[1]); }}>Auto</Button>
                        <Select size="small" value={cmapName} onChange={(e) => setCmapName(e.target.value)}>
                            {Object.keys(CMAPS).map((k) => <MenuItem key={k} value={k}>{k}</MenuItem>)}
                        </Select>
                    </>
                )}
            </Stack>

            <Paper variant="outlined" sx={{ mt: 2, height, overflow: "hidden",
                                            display: "flex", alignItems: "center", justifyContent: "center",
                                            bgcolor: variant === "mask" ? "#fafafa" : "#111" }}>
                {error ? <Typography color="error">{error}</Typography>
                    : img ? (
                        <TransformWrapper maxScale={40} doubleClick={{ mode: "reset" }}>
                            <TransformComponent wrapperStyle={{ width: "100%", height: "100%" }}>
                                <canvas ref={canvasRef} onMouseMove={onMove} onMouseLeave={() => setHover(null)}
                                        style={{ maxWidth: "100%", maxHeight: height, imageRendering: "pixelated" }} />
                            </TransformComponent>
                        </TransformWrapper>
                    ) : <Typography color="text.secondary">Press “Load” to fetch the image.</Typography>}
            </Paper>

            {img && (
                <Typography variant="body2" sx={{ mt: 1, fontFamily: "monospace", color: "text.secondary",
                                                  textAlign: "left", minHeight: 22 }}>
                    {hoverText()}
                </Typography>
            )}

            {img && variant === "value" && (
                <Box sx={{ mt: 1, display: "flex", alignItems: "center", gap: 1 }}>
                    <Typography variant="caption" color="text.secondary">{lo}</Typography>
                    <Box sx={{ flexGrow: 1, height: 12, borderRadius: 1,
                               background: `linear-gradient(to right, ${(CMAPS[cmapName] ?? CMAPS.Viridis)
                                   .map((s) => `rgb(${s[1]},${s[2]},${s[3]}) ${s[0] * 100}%`).join(",")})` }} />
                    <Typography variant="caption" color="text.secondary">{hi}</Typography>
                </Box>
            )}

            {img && variant === "mask" && legend && (
                <Box sx={{ mt: 1, display: "flex", flexWrap: "wrap", gap: 1, justifyContent: "center" }}>
                    <LegendChip color={GOOD} label="good (0)" />
                    {legend.map((e) => (
                        <LegendChip key={e.value} color={e.color}
                                    label={`${e.value} · ${e.labels.join(", ")}`} />
                    ))}
                </Box>
            )}
        </Box>
    );
}

function LegendChip({ color, label }: { color: number[]; label: string }) {
    return (
        <Box sx={{ display: "inline-flex", alignItems: "center", gap: 0.75, px: 1, py: 0.25,
                   border: "1px solid", borderColor: "divider", borderRadius: 1 }}>
            <Box sx={{ width: 14, height: 14, borderRadius: 0.5, bgcolor: cssRgb(color),
                       border: "1px solid rgba(0,0,0,.2)" }} />
            <Typography variant="caption">{label}</Typography>
        </Box>
    );
}

export default memo(TiffImageViewer);
