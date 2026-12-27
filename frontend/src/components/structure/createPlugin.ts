/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

// Mol* setup follows AareDB (G. Gotthard, PSI): adapted from its frontend/src/components/Structure/molstar/createPlugin.ts at 8ece2c2.
// Headless Mol* plugin (no mol-plugin-ui): the render core + state tree +
// builders, driven entirely by our own charter-styled controls. ALL molstar
// imports in the app live under components/structure/ so the lazy
// chunk boundary holds and a version upgrade touches one directory.
// molstar is pinned EXACTLY (5.11.0) — these are lib/ internal paths.
import { PluginContext } from 'molstar/lib/mol-plugin/context';
import { DefaultPluginSpec } from 'molstar/lib/mol-plugin/spec';
import { Color } from 'molstar/lib/mol-util/color';

export type { PluginContext };

export const CANVAS_BG = 0x000000; // black (aaredb: 0x0d1a26, steel/cryo dark stage)

export async function createStructurePlugin(
    canvas: HTMLCanvasElement,
    container: HTMLDivElement,
): Promise<PluginContext> {
    const spec = DefaultPluginSpec();
    const plugin = new PluginContext(spec);
    await plugin.init();
    const ok = await plugin.initViewerAsync(canvas, container);
    if (!ok) {
        plugin.dispose();
        throw new Error('WebGL initialization failed');
    }
    plugin.canvas3d?.setProps({
        renderer: { backgroundColor: Color(CANVAS_BG) },
        // No automatic camera resets when the scene's bounds change: the maps
        // and the blob marker land seconds after the model (async worker), and
        // the default behaviour zoomed the camera back out — losing a blob
        // deep-link position and its clip slab. All camera moves are ours
        // (loadModel's explicit reset, recenterCamera, flyToBlob).
        camera: { manualReset: true },
    });
    return plugin;
}
