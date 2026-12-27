/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import { PluginContext } from 'molstar/lib/mol-plugin/context';
import { Vec3 } from 'molstar/lib/mol-math/linear-algebra';

// Framing one difference-map peak: the camera looks at it from the side where the least of the model lies in
// front of it, close enough for the blob and what surrounds it (a haem is ~12 A across) to fill the view, and the
// clip planes cut a slab through it so that nothing further in front hides it and nothing further behind clutters it.
export const PEAK_DISTANCE_A = 26;  // camera to peak: a 45 degree field of view shows ~11 A above and below it
export const PEAK_SLAB_A = 5;       // the near and far clip planes this far in front of and behind the peak
export const PEAK_MAP_RADIUS_A = 10; // the maps are drawn within this radius of the peak, uncarved

// The 26 directions to the corners, edges and faces of a cube
const DIRECTIONS: Vec3[] = [];
for (let x = -1; x <= 1; x++)
    for (let y = -1; y <= 1; y++)
        for (let z = -1; z <= 1; z++)
            if (x || y || z)
                DIRECTIONS.push(Vec3.normalize(Vec3(), Vec3.create(x, y, z)));

// Atoms between the peak and the near clip plane, within 3 A of the line of sight
function atomsInFront(atoms: Float32Array, c: Vec3, dir: Vec3): number {
    let n = 0;
    for (let i = 0; i < atoms.length; i += 3) {
        const dx = atoms[i] - c[0], dy = atoms[i + 1] - c[1], dz = atoms[i + 2] - c[2];
        const t = dx * dir[0] + dy * dir[1] + dz * dir[2];
        if (t > 1.5 && t < PEAK_SLAB_A && dx * dx + dy * dy + dz * dz - t * t < 9)
            n++;
    }
    return n;
}

export function viewPeak(plugin: PluginContext, center: number[], atoms: Float32Array, durationMs: number): void {
    const camera = plugin.canvas3d?.camera;
    if (!camera) return;
    const c = Vec3.create(center[0], center[1], center[2]);
    // the current direction first, so that it is kept where no other is clearer
    const current = Vec3.normalize(Vec3(), Vec3.sub(Vec3(), camera.state.position, camera.state.target));
    let best = current;
    let bestCount = atomsInFront(atoms, c, current);
    let bestDot = 1;
    for (const d of DIRECTIONS) {
        const n = atomsInFront(atoms, c, d);
        const dot = Vec3.dot(d, current);
        if (n < bestCount || (n === bestCount && dot > bestDot)) {
            best = d;
            bestCount = n;
            bestDot = dot;
        }
    }
    // "up" as close to the current one as the new direction allows
    const up = Vec3.scaleAndAdd(Vec3(), camera.state.up, best, -Vec3.dot(camera.state.up, best));
    if (Vec3.magnitude(up) < 1e-3)
        Vec3.cross(up, best, Math.abs(best[0]) < 0.9 ? Vec3.unitX : Vec3.unitY);
    Vec3.normalize(up, up);
    camera.setState({
        target: c,
        position: Vec3.scaleAndAdd(Vec3(), c, best, PEAK_DISTANCE_A),
        up,
        radius: PEAK_SLAB_A,
    }, durationMs);
}
