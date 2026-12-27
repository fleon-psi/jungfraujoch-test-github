/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import React, {useCallback, useEffect, useRef, useState} from "react";
import {Alert, Box, IconButton, Tooltip, Typography} from "@mui/material";
import ChevronLeftIcon from "@mui/icons-material/ChevronLeft";
import ChevronRightIcon from "@mui/icons-material/ChevronRight";
import ZoomOutMapIcon from "@mui/icons-material/ZoomOutMap";
import type {PluginContext} from "molstar/lib/mol-plugin/context";
import {authHeaders, noteResponse} from "../auth";
import type {rugnux_live_blob} from "../client";
import MolstarCanvas from "./structure/MolstarCanvas";
import {applyModelDisplay, clearScene, getStructureAtoms, getStructureBox, LoadedModel, loadModel, ReprMode}
    from "./structure/loadModel";
import {loadMapLayer, MAP_COLORS, MapLayer, removeMapLayer, setLayerVisible} from "./structure/loadMaps";
import {FullCellMap, fullCellFromCcp4, prepareMap} from "./structure/densityCrop";
import {revealCamera} from "./structure/reveal";
import {fitCamera} from "./structure/fitCamera";
import {PEAK_MAP_RADIUS_A, viewPeak} from "./structure/peakView";


// A glance at the model rugnux live placed - refined, where the run refined it - in its density: cartoon,
// 2mFo-DFc at 1 sigma, mFo-DFc at +-3 sigma and (where the data carry anomalous signal) the anomalous difference
// map at 4 sigma, in Mol*. Set up as aaredb's structure viewer (gitea.psi.ch/mx/aaredb, pages/StructureView.tsx
// and components/Structure/, the PSI MX group's own code): its plugin, Coot mouse controls, model presets, map
// meshes, crop and carve - on a black stage, the model fitted to the panel (fitCamera.ts), and again whenever the
// panel changes shape. It is not a viewer to work in: what it shows is gone with the next
// collection, so the controls are a toggle for the difference map and arrows through the refined model's
// difference-map peaks (the blobs of the live result, highest first), in a bar over the stage. Every map is carved
// within the same radius of the atoms (aaredb carves 2Fo-Fc only); at a peak the maps are drawn uncarved within
// a sphere about it instead, and the camera frames it in a slab (peakView.ts). The first model makes an entrance
// (reveal.ts). Mol* is only loaded with this component (React.lazy in RugnuxPage), and every Mol* import lives in
// ./structure.

type Kind = 'twofofc' | 'fofc' | 'anom';
const MAP_NAME: Record<Kind, '2fofc' | 'fofc' | 'anom'> = {twofofc: '2fofc', fofc: 'fofc', anom: 'anom'};
// The 2Fo-Fc mesh dimmed, so that the cartoon (whole model) and the difference density (at a peak) show through it
const TWOFOFC_ALPHA = {model: 0.35, peak: 0.5};
const KIND_WORD: Record<rugnux_live_blob['kind'], string> = {
    ION: 'ion', WATER: 'water', LIGAND: 'ligand', MODEL_ERROR: 'model error', UNASSIGNED: 'unassigned'};

// ["peak 1/20 · 23.4 σ · anom 12.1 σ", "ion · NE2 HIS A19 1.9 Å"]; the anomalous peak only where the data carry
// anomalous signal
function peakLabel(p: rugnux_live_blob, i: number, n: number, anomalousSignal: boolean): [string, string] {
    const near = p.nearest_atom_distance_A != null ? `${p.nearest_atom} ${p.nearest_atom_distance_A.toFixed(1)} Å` : '';
    const anom = anomalousSignal && p.anomalous_sigma != null ? ` · anom ${p.anomalous_sigma.toFixed(1)} σ` : '';
    return [`peak ${i + 1}/${n} · ${p.peak_sigma.toFixed(1)} σ${anom}`, [KIND_WORD[p.kind], near].filter(Boolean).join(' · ')];
}

const hex = (c: number) => '#' + c.toString(16).padStart(6, '0');

async function fetchBytes(path: string, signal: AbortSignal): Promise<ArrayBuffer | undefined> {
    const res = await fetch(path, {headers: authHeaders(), signal});
    noteResponse(res);
    if (res.status === 404)
        return undefined;
    if (!res.ok)
        throw new Error(`${path}: HTTP ${res.status}`);
    return res.arrayBuffer();
}

const REVEAL_MS = 1600;
const reducedMotion = () => window.matchMedia?.('(prefers-reduced-motion: reduce)').matches ?? false;
const nextFrames = () => new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)));

// resultKey: changes when a new result is there to load; anomalous: it has an anomalous difference map;
// anomalousSignal: the data carry usable anomalous signal, so that map is worth showing from the start;
// fill: take the parent's height (the live page's stage) instead of the viewer's own; peaks: the blobs of the
// refined model's difference map, in the model's frame.
function RugnuxStructureViewer({resultKey, anomalous, anomalousSignal, fill, peaks}:
                                   { resultKey: string, anomalous: boolean, anomalousSignal: boolean, fill?: boolean,
                                       peaks?: rugnux_live_blob[] }) {
    const pluginRef = useRef<PluginContext | null>(null);
    const [pluginReady, setPluginReady] = useState(0);
    const [error, setError] = useState<string>();
    const [modelLoading, setModelLoading] = useState(true);
    const [mapsLoading, setMapsLoading] = useState(false);
    const layersRef = useRef<Partial<Record<Kind, MapLayer>>>({});
    const modelRefsRef = useRef<LoadedModel['refs']>({});
    // The full-cell maps and the atoms, for the maps about a peak; the layers drawn about the peak shown
    const fullRef = useRef<Partial<Record<Kind, FullCellMap>>>({});
    const atomsRef = useRef<Float32Array>(new Float32Array(0));
    const regionRef = useRef<Partial<Record<Kind, MapLayer>>>({});
    // The peak shown (index into `sorted`), null for the whole model. Steps run one after another; a step
    // overtaken by a later click is skipped.
    const [peak, setPeak] = useState<number | null>(null);
    const peakRef = useRef<number | null>(null);
    const stepQueue = useRef<Promise<void>>(Promise.resolve());
    const stepToken = useRef(0);
    const sorted = [...(peaks ?? [])].sort((a, b) => b.peak_sigma - a.peak_sigma);
    const sortedRef = useRef(sorted);
    sortedRef.current = sorted;
    // First load frames the molecule; later results keep the user's camera and clip (aaredb StructureView.tsx:117-121)
    const sceneLoadedRef = useRef(false);
    const [hasMap, setHasMap] = useState<Record<Kind, boolean>>({twofofc: false, fofc: false, anom: false});
    // The stage stays dark until the first model and its maps are in, then fades up as the camera eases in.
    const [revealed, setRevealed] = useState(false);
    const stageRef = useRef<HTMLDivElement>(null);

    // aaredb factory defaults (state/viewerDefaults.ts:16-23); anomalous as a difference map, +4 sigma
    const SIGMA: Record<Kind, number> = {twofofc: 1.0, fofc: 3.0, anom: 4.0};
    const REPR: ReprMode = 'cartoon';
    const [show, setShow] = useState<Record<Kind, boolean>>({twofofc: true, fofc: true, anom: anomalousSignal});
    const showRef = useRef(show);
    showRef.current = show;

    const onPluginReady = useCallback((plugin: PluginContext) => {
        pluginRef.current = plugin;
        setPluginReady(n => n + 1);
    }, []);

    // The model, then its maps (aaredb StructureView.tsx maybeLoad / computeAndAttachMaps, 212-295): each map cropped
    // to the model's box + 6 A and carved 4.5 A around the atoms.
    useEffect(() => {
        const plugin = pluginRef.current;
        if (!plugin)
            return;
        const abort = new AbortController();
        (async () => {
            setModelLoading(true);
            setMapsLoading(false);
            setError(undefined);
            try {
                stepToken.current++;
                peakRef.current = null;
                setPeak(null);
                await clearScene(plugin);
                layersRef.current = {};
                regionRef.current = {};
                fullRef.current = {};
                setHasMap({twofofc: false, fofc: false, anom: false});
                const [cif, map2, map1, mapA] = await Promise.all([
                    fetchBytes("/rugnux/model.cif", abort.signal),
                    fetchBytes("/rugnux/map.ccp4?type=2fofc", abort.signal),
                    fetchBytes("/rugnux/map.ccp4?type=fofc", abort.signal),
                    anomalous ? fetchBytes("/rugnux/map.ccp4?type=anom", abort.signal) : undefined]);
                if (abort.signal.aborted)
                    return;
                if (!cif) {
                    setError("No placed model");
                    return;
                }
                const firstScene = !sceneLoadedRef.current;
                const loaded = await loadModel(plugin, cif, 'model', {resetCamera: firstScene, format: 'mmcif'});
                sceneLoadedRef.current = true;
                modelRefsRef.current = loaded.refs;
                applyModelDisplay(plugin, loaded.refs, REPR, false);
                const box = getStructureBox(loaded.structure);
                const crop = box ? {...box, marginA: 6} : null;
                const atoms = getStructureAtoms(loaded.structure);
                atomsRef.current = atoms;
                setModelLoading(false);
                setMapsLoading(true);
                const maps: [Kind, '2fofc' | 'fofc' | 'anom', ArrayBuffer | undefined][] =
                    [['twofofc', '2fofc', map2], ['fofc', 'fofc', map1], ['anom', 'anom', mapA]];
                for (const [kind, name, bytes] of maps) {
                    if (!bytes || abort.signal.aborted)
                        continue;
                    const full = fullCellFromCcp4(bytes);
                    fullRef.current[kind] = full;
                    const computed = prepareMap(name, full, crop, atoms.length ? atoms : null);
                    const layer = await loadMapLayer(plugin, computed, name, SIGMA[kind], TWOFOFC_ALPHA.model);
                    layersRef.current[kind] = layer;
                    if (!showRef.current[kind])
                        setLayerVisible(plugin, layer, false);
                    setHasMap(h => ({...h, [kind]: true}));
                }
                if (firstScene && !abort.signal.aborted) {
                    await nextFrames();   // the camera reset loadModel asked for is applied on a draw
                    fitCamera(plugin, atoms, 0);
                    if (!reducedMotion())
                        revealCamera(plugin, REVEAL_MS);
                }
            } catch (e) {
                if (!abort.signal.aborted)
                    setError(e instanceof Error ? e.message : String(e));
            } finally {
                if (!abort.signal.aborted) {
                    setModelLoading(false);
                    setMapsLoading(false);
                    setRevealed(true);
                }
            }
        })();
        return () => abort.abort();
    }, [pluginReady, resultKey, anomalous]);

    // The panel changed shape: the whole model is fitted to it again (a peak keeps its own view)
    useEffect(() => {
        const stage = stageRef.current;
        if (!stage)
            return;
        const observer = new ResizeObserver(() => {
            const plugin = pluginRef.current;
            if (plugin && sceneLoadedRef.current && peakRef.current === null) {
                plugin.handleResize();
                fitCamera(plugin, atomsRef.current, 0);
            }
        });
        observer.observe(stage);
        return () => observer.disconnect();
    }, []);

    const toggleLayer = useCallback((kind: Kind, visible: boolean) => {
        setShow(s => ({...s, [kind]: visible}));
        const plugin = pluginRef.current;
        const layer = peakRef.current === null ? layersRef.current[kind] : regionRef.current[kind];
        if (plugin && layer)
            setLayerVisible(plugin, layer, visible);
    }, []);

    // Show peak i (null: the whole model): the maps about the model give way to the maps about the peak, and the
    // camera frames it.
    const showPeak = useCallback(async (i: number | null) => {
        const plugin = pluginRef.current;
        if (!plugin)
            return;
        for (const layer of Object.values(regionRef.current))
            await removeMapLayer(plugin, layer);
        regionRef.current = {};
        for (const [kind, layer] of Object.entries(layersRef.current) as [Kind, MapLayer][])
            setLayerVisible(plugin, layer, i === null && showRef.current[kind]);
        // at a peak the side chains about it matter: sticks over the cartoon
        applyModelDisplay(plugin, modelRefsRef.current, i === null ? REPR : 'both', false);
        if (i === null) {
            plugin.managers.camera.reset(undefined, 0);
            await nextFrames();   // the reset is applied on a draw; the fit starts from it
            fitCamera(plugin, atomsRef.current, reducedMotion() ? 0 : 400);
            return;
        }
        const p = sortedRef.current[i];
        const centre = [p.x, p.y, p.z];
        viewPeak(plugin, centre, atomsRef.current, reducedMotion() ? 0 : 400);
        for (const [kind, full] of Object.entries(fullRef.current) as [Kind, FullCellMap][]) {
            const map = prepareMap(MAP_NAME[kind], full, {min: centre, max: centre, marginA: PEAK_MAP_RADIUS_A},
                Float32Array.from(centre), PEAK_MAP_RADIUS_A);
            const layer = await loadMapLayer(plugin, map, MAP_NAME[kind], SIGMA[kind], TWOFOFC_ALPHA.peak);
            regionRef.current[kind] = layer;
            if (!showRef.current[kind])
                setLayerVisible(plugin, layer, false);
        }
    }, []);

    const step = useCallback((i: number | null) => {
        const token = ++stepToken.current;
        peakRef.current = i;
        setPeak(i);
        stepQueue.current = stepQueue.current
            .then(() => token === stepToken.current ? showPeak(i) : undefined)
            .catch(e => setError(e instanceof Error ? e.message : String(e)));
    }, [showPeak]);

    const n = sorted.length;
    const busy = modelLoading || mapsLoading;
    const [label, detail] = peak === null
        ? [`${n} Fo−Fc peak${n === 1 ? '' : 's'}`, `highest ${sorted[0]?.peak_sigma.toFixed(1)} σ`]
        : peakLabel(sorted[peak], peak, n, anomalousSignal);
    const arrow = {color: '#c9d3e6', '&.Mui-disabled': {color: 'rgba(154,165,196,.3)'}};

    return (
        <Box sx={{display: 'flex', flexDirection: 'column', bgcolor: '#000', borderRadius: 1, overflow: 'hidden',
            height: fill ? '100%' : {xs: '55vh', md: 'clamp(520px, 64vh, 820px)'}, minHeight: fill ? 0 : undefined}}>
            {/* the bar over the stage: the difference-map peaks, highest first, and the difference map on or off */}
            <Box sx={{display: 'flex', flexWrap: 'wrap', alignItems: 'center', columnGap: 0.5, px: 0.5, minHeight: 40,
                flexShrink: 0, bgcolor: '#0b1020', borderBottom: '1px solid rgba(154,165,196,.2)'}}>
                <Box sx={{display: 'flex', alignItems: 'center', gap: 0.5, flex: '1 1 250px', minWidth: 0}}>
                {n > 0 && <>
                    <IconButton size="small" aria-label="previous peak" sx={arrow}
                                disabled={busy || peak === null || peak === 0} onClick={() => step(peak! - 1)}>
                        <ChevronLeftIcon fontSize="small"/>
                    </IconButton>
                    <Box title={`${label} · ${detail}`} sx={{minWidth: 0, lineHeight: 1.25, fontVariantNumeric: 'tabular-nums'}}>
                        <Typography noWrap sx={{fontSize: '0.8rem', fontWeight: 600, color: '#e9edf7'}}>{label}</Typography>
                        <Typography noWrap sx={{fontSize: '0.72rem', color: '#9aa5c4'}}>{detail}</Typography>
                    </Box>
                    <IconButton size="small" aria-label="next peak" sx={arrow}
                                disabled={busy || peak === n - 1} onClick={() => step(peak === null ? 0 : peak + 1)}>
                        <ChevronRightIcon fontSize="small"/>
                    </IconButton>
                    {peak !== null &&
                        <Tooltip title="Whole model">
                            <IconButton size="small" aria-label="whole model" sx={arrow} onClick={() => step(null)}>
                                <ZoomOutMapIcon fontSize="small"/>
                            </IconButton>
                        </Tooltip>}
                </>}
                </Box>
                {hasMap.fofc && (
                    <Tooltip title={`mFo−DFc at ±${SIGMA.fofc.toFixed(0)} σ (green positive, red negative); 2mFo−DFc at ${SIGMA.twofofc.toFixed(0)} σ in blue`}>
                        <Box component="button" type="button" onClick={() => toggleLayer('fofc', !show.fofc)} disabled={mapsLoading}
                             sx={{display: 'inline-flex', alignItems: 'center', gap: 0.75, flexShrink: 0, ml: 'auto', mr: 0.5, my: 0.5,
                                 px: 1, height: 26, borderRadius: '13px', border: '1px solid', cursor: 'pointer',
                                 borderColor: show.fofc ? 'primary.main' : 'rgba(154,165,196,.3)', bgcolor: 'rgba(8,12,26,.8)',
                                 color: show.fofc ? '#e9edf7' : '#9aa5c4', fontSize: '0.75rem', fontFamily: 'inherit'}}>
                            <Box sx={{width: 8, height: 8, borderRadius: '2px', bgcolor: hex(MAP_COLORS.fofcPos)}}/>
                            Fo−Fc
                        </Box>
                    </Tooltip>)}
            </Box>
            <Box ref={stageRef} sx={{position: 'relative', flexGrow: 1, minHeight: 0}}>
                <Box sx={{position: 'absolute', inset: 0, opacity: revealed ? 1 : 0,
                    transition: 'opacity 900ms ease-out', '@media (prefers-reduced-motion: reduce)': {transition: 'none'}}}>
                    <MolstarCanvas onReady={onPluginReady}/>
                </Box>
                {(modelLoading || (mapsLoading && !revealed)) && !error && <Box sx={{position: 'absolute', inset: 0, display: 'flex', alignItems: 'center',
                    justifyContent: 'center', pointerEvents: 'none'}}>
                    <Typography sx={{fontSize: '0.875rem', color: '#8aa0b5'}}>
                        {modelLoading ? 'loading model…' : 'computing density maps…'}</Typography>
                </Box>}
                {error && <Alert severity="warning" sx={{position: 'absolute', top: 8, left: 8}}>{error}</Alert>}
                {!modelLoading && !mapsLoading && !hasMap.twofofc && !error &&
                    <Typography sx={{position: 'absolute', bottom: 8, right: 12, fontSize: '0.8rem', color: '#8aa0b5'}}>No maps</Typography>}
            </Box>
        </Box>
    );
}

export default RugnuxStructureViewer;
