/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import { PluginContext } from 'molstar/lib/mol-plugin/context';
import { setSubtreeVisibility } from 'molstar/lib/mol-plugin/behavior/static/state';
import { Color } from 'molstar/lib/mol-util/color';

// The unexplained blobs of the refined model's difference map as small spheres, one structure per reading so each
// gets its own colour. Colours stay clear of the maps (blue 2Fo-Fc, green/red Fo-Fc, magenta anomalous) and of the
// chain palette (loadModel.ts).
export const BLOB_COLORS: Record<string, number> = {
    LIGAND: 0xffe000,       // yellow
    WATER: 0x40e0ff,        // cyan
    ION: 0xffffff,          // white
    MODEL_ERROR: 0xff8c00,  // orange
    UNASSIGNED: 0x9e9e9e,   // grey
};

// What the hover label shows as the residue name
const RESIDUE: Record<string, string> = {LIGAND: 'LIG', WATER: 'WAT', ION: 'ION', MODEL_ERROR: 'ERR', UNASSIGNED: 'UNK'};

export interface Blob { kind: string; x: number; y: number; z: number; peak_sigma: number; }

// One PDB HETATM record (fixed columns): the peak height in sigma goes in the B column.
function hetatm(serial: number, b: Blob): string {
    const num = (v: number, w: number, d: number) => v.toFixed(d).padStart(w);
    return 'HETATM' + String(serial).padStart(5) + '  O   ' + (RESIDUE[b.kind] ?? 'UNK') + ' X'
        + String(serial).padStart(4) + '    ' + num(b.x, 8, 3) + num(b.y, 8, 3) + num(b.z, 8, 3)
        + '  1.00' + num(Math.min(b.peak_sigma, 999), 6, 2) + '           O';
}

/** Load the blobs; returns the refs to show or hide them by (setBlobsVisible). */
export async function loadBlobs(plugin: PluginContext, blobs: Blob[], visible: boolean): Promise<string[]> {
    const refs: string[] = [];
    for (const [kind, color] of Object.entries(BLOB_COLORS)) {
        const mine = blobs.filter(b => b.kind === kind);
        if (mine.length === 0)
            continue;
        const pdb = mine.map((b, i) => hetatm(i + 1, b)).join('\n') + '\nEND\n';
        const data = await plugin.builders.data.rawData({ data: pdb, label: `blobs ${kind}` });
        const trajectory = await plugin.builders.structure.parseTrajectory(data, 'pdb');
        const model = await plugin.builders.structure.createModel(trajectory);
        const structure = await plugin.builders.structure.createStructure(model);
        await plugin.builders.structure.representation.addRepresentation(structure, {
            type: 'spacefill',
            typeParams: { sizeFactor: 0.45 },
            color: 'uniform',
            colorParams: { value: Color(color) },
        });
        refs.push(data.ref);
        if (!visible) setSubtreeVisibility(plugin.state.data, data.ref, true);
    }
    return refs;
}

export function setBlobsVisible(plugin: PluginContext, refs: string[], visible: boolean): void {
    // setSubtreeVisibility's boolean is "isHidden"
    for (const ref of refs) setSubtreeVisibility(plugin.state.data, ref, !visible);
}
