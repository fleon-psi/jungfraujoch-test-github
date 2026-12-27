/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import { PluginContext } from 'molstar/lib/mol-plugin/context';
import { Vec3 } from 'molstar/lib/mol-math/linear-algebra';

// The camera moved along its line of sight until the atoms fill the panel: Mol*'s own reset frames the
// structure's bounding sphere within the panel's shorter side, which leaves a compact molecule small in a
// wide or tall panel. Here the atoms' extent across and up the view is what has to fit, with a little air,
// so the model is as large as the panel lets it be, whatever the panel's shape; the view direction and the
// focus radius (the clipping) are left as they are.
const AIR = 1.08;

export function fitCamera(plugin: PluginContext, atoms: Float32Array, durationMs: number): void {
    const camera = plugin.canvas3d?.camera;
    if (!camera || atoms.length < 3)
        return;
    const s = camera.getSnapshot();
    const dir = Vec3.normalize(Vec3(), Vec3.sub(Vec3(), s.position, s.target));
    const up = Vec3.normalize(Vec3(), Vec3.sub(Vec3(), s.up, Vec3.scale(Vec3(), dir, Vec3.dot(s.up, dir))));
    const right = Vec3.cross(Vec3(), up, dir);
    const n = atoms.length / 3;
    const centre = Vec3();
    for (let i = 0; i < atoms.length; i += 3)
        Vec3.add(centre, centre, Vec3.create(atoms[i], atoms[i + 1], atoms[i + 2]));
    Vec3.scale(centre, centre, 1 / n);
    let hx = 0, hy = 0, hz = 0;
    const d = Vec3();
    for (let i = 0; i < atoms.length; i += 3) {
        Vec3.sub(d, Vec3.create(atoms[i], atoms[i + 1], atoms[i + 2]), centre);
        hx = Math.max(hx, Math.abs(Vec3.dot(d, right)));
        hy = Math.max(hy, Math.abs(Vec3.dot(d, up)));
        hz = Math.max(hz, Math.abs(Vec3.dot(d, dir)));
    }
    const { width, height } = camera.viewport;
    const t = Math.tan(s.fov / 2);
    // the extent across the view fits the width, the one up the view the height; the nearest atoms sit hz
    // in front of the centre
    const distance = Math.max(hy / t, hx / (t * Math.max(width / Math.max(height, 1), 1e-3))) * AIR + hz;
    camera.setState({ ...s, target: centre, position: Vec3.add(Vec3(), centre, Vec3.scale(Vec3(), dir, distance)) },
        durationMs, { easing: 'cubic-out' });
}
