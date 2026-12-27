/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import { PluginContext } from 'molstar/lib/mol-plugin/context';
import { Quat, Vec3 } from 'molstar/lib/mol-math/linear-algebra';

// The entrance of a freshly placed model: the camera starts further out and turned a little about the vertical,
// then eases in to the view a plain reset frames. Only the camera moves, and it ends exactly where the reset put
// it, so nothing after the reveal differs from a viewer without one.
export function revealCamera(plugin: PluginContext, durationMs: number): void {
    const camera = plugin.canvas3d?.camera;
    if (!camera) return;
    const end = camera.getSnapshot();
    const dir = Vec3.sub(Vec3(), end.position, end.target);
    Vec3.transformQuat(dir, dir, Quat.setAxisAngle(Quat(), end.up, -0.6));   // about 35 degrees
    Vec3.scale(dir, dir, 2.2);
    camera.setState({ ...end, position: Vec3.add(Vec3(), end.target, dir) }, 0);
    camera.setState(end, durationMs, { easing: 'cubic-out' });
}
