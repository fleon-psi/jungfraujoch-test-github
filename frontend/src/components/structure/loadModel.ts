/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

// Adapted from aaredb (gitea.psi.ch/mx/aaredb, the PSI MX group's own code), frontend/src/components/Structure/molstar/loadModel.ts (format option, atom coordinates) at 8ece2c2.
import { PluginContext } from 'molstar/lib/mol-plugin/context';
import { StateObjectSelector } from 'molstar/lib/mol-state';
import { setSubtreeVisibility } from 'molstar/lib/mol-plugin/behavior/static/state';
import { Color } from 'molstar/lib/mol-util/color';

// Chain palette chosen to stay clear of the density colors: no greens (Fo-Fc+),
// no reds/oranges (Fo-Fc− reads orange on some screens) and no strong blues
// (2Fo-Fc). Silver → violet → pink → sand → slate, cycled per chain.
const CHAIN_COLORS = [0xc2cbd6, 0xb18ae0, 0xe08ac2, 0xd8c9a3, 0x8291a5].map(Color);
const CHAIN_PALETTE = {
    palette: {
        name: 'colors' as const,
        params: { list: { kind: 'set' as const, colors: CHAIN_COLORS } },
    },
};

// Sticks: carbons in the chain's colour, not Mol*'s default palette, whose greens read as Fo-Fc density; the
// riding hydrogens a refined model carries are left out.
const STICK_COLORS = { carbonColor: { name: 'chain-id' as const, params: { ...CHAIN_PALETTE, asymId: 'auth' as const } } };

// Load a PDB model from bytes into the plugin's state tree. All representations
// are built up front with stable refs; "representation mode" and waters are
// pure visibility flips (setSubtreeVisibility), so switching is instant.

export type ReprMode = 'cartoon' | 'sticks' | 'both';

export interface LoadedModel {
    structure: StateObjectSelector;
    refs: {
        polymerCartoon?: string;
        polymerSticks?: string;
        ligand?: string;
        water?: string;
    };
}

export async function loadModel(
    plugin: PluginContext,
    bytes: ArrayBuffer,
    label: string,
    opts?: { resetCamera?: boolean, format?: 'pdb' | 'mmcif' },
): Promise<LoadedModel> {
    const text = new TextDecoder().decode(bytes);
    const data = await plugin.builders.data.rawData({ data: text, label });
    const trajectory = await plugin.builders.structure.parseTrajectory(data, opts?.format ?? 'pdb');
    const model = await plugin.builders.structure.createModel(trajectory);
    const structure = await plugin.builders.structure.createStructure(model);

    const refs: LoadedModel['refs'] = {};

    const polymer = await plugin.builders.structure.tryCreateComponentStatic(structure, 'polymer');
    if (polymer) {
        const cartoon = await plugin.builders.structure.representation.addRepresentation(polymer, {
            type: 'cartoon',
            color: 'chain-id',
            colorParams: CHAIN_PALETTE,
        });
        refs.polymerCartoon = cartoon.ref;
        const sticks = await plugin.builders.structure.representation.addRepresentation(polymer, {
            type: 'ball-and-stick',
            typeParams: { ignoreHydrogens: true },
            color: 'element-symbol',
            colorParams: STICK_COLORS,
        });
        refs.polymerSticks = sticks.ref;
    }
    const ligand = await plugin.builders.structure.tryCreateComponentStatic(structure, 'ligand');
    if (ligand) {
        const r = await plugin.builders.structure.representation.addRepresentation(ligand, {
            type: 'ball-and-stick',
            typeParams: { ignoreHydrogens: true },
            color: 'element-symbol',
            colorParams: STICK_COLORS,
        });
        refs.ligand = r.ref;
    }
    const water = await plugin.builders.structure.tryCreateComponentStatic(structure, 'water');
    if (water) {
        const r = await plugin.builders.structure.representation.addRepresentation(water, {
            type: 'ball-and-stick',
        });
        refs.water = r.ref;
    }

    // defaults: cartoon + ligand sticks; polymer sticks and waters hidden
    if (refs.polymerSticks) setSubtreeVisibility(plugin.state.data, refs.polymerSticks, true);
    if (refs.water) setSubtreeVisibility(plugin.state.data, refs.water, true);

    // Skippable so a pipeline/pair switch keeps the user's view and clip —
    // the models of one run share the same crystal frame (assuming they align).
    if (opts?.resetCamera !== false) plugin.managers.camera.reset();
    return { structure, refs };
}

/** Apply a representation mode + waters flag as visibility flips. */
export function applyModelDisplay(
    plugin: PluginContext,
    refs: LoadedModel['refs'],
    mode: ReprMode,
    showWaters: boolean,
): void {
    const s = plugin.state.data;
    // setSubtreeVisibility's boolean is "isHidden"
    if (refs.polymerCartoon) setSubtreeVisibility(s, refs.polymerCartoon, mode === 'sticks');
    if (refs.polymerSticks) setSubtreeVisibility(s, refs.polymerSticks, mode === 'cartoon');
    if (refs.water) setSubtreeVisibility(s, refs.water, !showWaters);
}

export async function clearScene(plugin: PluginContext): Promise<void> {
    await plugin.clear();
}

/** Cartesian bounding box (Å) of a loaded structure — the density worker crops
 *  the periodic map to this region (+margin) so the mesh hugs the model instead
 *  of drawing one displaced unit-cell block. */
export function getStructureBox(
    structure: StateObjectSelector,
): { min: number[]; max: number[] } | null {
    const data = (structure as { data?: { boundary?: { box?: { min: ArrayLike<number>; max: ArrayLike<number> } } } }).data;
    const box = data?.boundary?.box;
    if (!box) return null;
    return { min: Array.from(box.min).slice(0, 3), max: Array.from(box.max).slice(0, 3) };
}
/** Cartesian coordinates (A) of every atom of a loaded structure, xyz flat - what the 2Fo-Fc map is carved
 *  around (aaredb reads them from the PDB text, parsePdbAtoms; here the model comes as mmCIF). */
export function getStructureAtoms(structure: StateObjectSelector): Float32Array {
    const s = (structure as { data?: { units: ReadonlyArray<{ elements: ArrayLike<number>, conformation: {
        x: (e: number) => number, y: (e: number) => number, z: (e: number) => number } }> } }).data;
    if (!s) return new Float32Array(0);
    const xyz: number[] = [];
    for (const unit of s.units)
        for (let i = 0; i < unit.elements.length; i++) {
            const e = unit.elements[i];
            xyz.push(unit.conformation.x(e), unit.conformation.y(e), unit.conformation.z(e));
        }
    return new Float32Array(xyz);
}
