/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

// Adapted from aaredb (gitea.psi.ch/mx/aaredb, the PSI MX group's own code), frontend/src/components/Structure/MolstarCanvas.tsx at 8ece2c2.
import React, { useEffect, useRef, useState } from 'react';
import { Box, Typography } from '@mui/material';
import type { PluginContext } from 'molstar/lib/mol-plugin/context';
import { createStructurePlugin } from './createPlugin';
import { applyCootBindings, wireCootRotate, wireMiddleClickRecenter, wireScrollClip, wireModifierDragRestart } from './cootControls';

// A Mol* WebGL surface: owns the plugin lifecycle (init → onReady → dispose on
// unmount), resize handling and context-loss recovery. At most TWO mount at a
// time (the viewer + its side-by-side compare pane — WebGL contexts are a
// limited browser resource); cards and lists show <img> snapshots only.

const MolstarCanvas: React.FC<{
    onReady: (plugin: PluginContext) => void;
}> = ({ onReady }) => {
    const containerRef = useRef<HTMLDivElement>(null);
    const pluginRef = useRef<PluginContext | null>(null);
    const [contextLost, setContextLost] = useState(false);
    const [initError, setInitError] = useState<string | null>(null);

    useEffect(() => {
        let disposed = false;
        const container = containerRef.current;
        if (!container) return undefined;

        // A FRESH canvas per effect run: Mol*'s dispose() deliberately loses the
        // WebGL context, so under StrictMode's mount→unmount→mount the second
        // init on a reused <canvas> would start dead ("context lost").
        const canvas = document.createElement('canvas');
        canvas.style.width = '100%';
        canvas.style.height = '100%';
        canvas.style.display = 'block';
        container.appendChild(canvas);

        let unwireControls: (() => void) | null = null;
        (async () => {
            try {
                // One-tick deferral: StrictMode's throwaway first pass unmounts
                // synchronously, so this skips its WebGL init entirely (and with
                // it the ResizeObserver noise from aborting Mol* mid-attach).
                await new Promise((r) => setTimeout(r, 0));
                if (disposed) return;
                const plugin = await createStructurePlugin(canvas, container);
                if (disposed) {
                    plugin.dispose();
                    return;
                }
                pluginRef.current = plugin;
                // coot control profile: left rotate · right zoom · middle pan ·
                // middle-click recenter on residue · scroll clip
                applyCootBindings(plugin);
                const unRecenter = wireMiddleClickRecenter(plugin);
                const unClip = wireScrollClip(plugin);
                const unRestart = wireModifierDragRestart(canvas);
                const unRotate = wireCootRotate(plugin);
                unwireControls = () => { unRecenter(); unClip(); unRestart(); unRotate(); };
                if (import.meta.env.DEV) {
                    (window as unknown as Record<string, unknown>).__structurePlugin = plugin;
                }
                onReady(plugin);
            } catch (e) {
                if (!disposed) setInitError(e instanceof Error ? e.message : 'viewer init failed');
            }
        })();

        const onLost = (e: Event) => {
            e.preventDefault();
            if (!disposed) setContextLost(true);
        };
        canvas.addEventListener('webglcontextlost', onLost);

        const ro = new ResizeObserver(() => pluginRef.current?.handleResize());
        ro.observe(container);

        return () => {
            disposed = true;
            ro.disconnect();
            canvas.removeEventListener('webglcontextlost', onLost);
            unwireControls?.();
            pluginRef.current?.dispose();
            pluginRef.current = null;
            canvas.remove();
            setContextLost(false);
            setInitError(null);
        };
        // eslint-disable-next-line react-hooks/exhaustive-deps
    }, []);

    return (
        <Box ref={containerRef} sx={{ position: 'absolute', inset: 0, overflow: 'hidden' }}>
            {(contextLost || initError) && (
                <Box sx={{ position: 'absolute', inset: 0, display: 'flex', alignItems: 'center', justifyContent: 'center', bgcolor: 'rgba(0,0,0,.88)' }}>
                    <Typography
                        role={contextLost ? 'button' : undefined}
                        tabIndex={contextLost ? 0 : undefined}
                        onClick={contextLost ? () => window.location.reload() : undefined}
                        sx={{ fontSize: '0.875rem', color: '#dfe7ef', cursor: contextLost ? 'pointer' : 'default' }}
                    >
                        {contextLost ? 'Graphics context lost — click to reload the viewer' : `Viewer failed to start: ${initError}`}
                    </Typography>
                </Box>
            )}
        </Box>
    );
};

export default MolstarCanvas;
