/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

// Adapted from aaredb (gitea.psi.ch/mx/aaredb, the PSI MX group's own code), frontend/src/components/Structure/molstar/cootControls.ts (camera sync and residue pick left out) at 8ece2c2.
import { PluginContext } from 'molstar/lib/mol-plugin/context';
import { DefaultTrackballBindings } from 'molstar/lib/mol-canvas3d/controls/trackball';
import { Binding } from 'molstar/lib/mol-util/binding';
import { ButtonsType, ModifiersKeys } from 'molstar/lib/mol-util/input/input-observer';
import { StructureElement } from 'molstar/lib/mol-model/structure';
import { Loci } from 'molstar/lib/mol-model/loci';
import { Vec3, Quat } from 'molstar/lib/mol-math/linear-algebra';
import { cootTrackball, toTrackballCoords } from './cootTrackball';

// The "coot" control profile — the mouse language crystallographers already
// know from Coot:
//   left drag      rotate — Coot 0.9.8's virtual trackball (wireCootRotate)
//   right drag     zoom in/out
//   middle drag    pan (translate)
//   middle CLICK   recenter on the clicked residue (distance/orientation kept)
//   scroll         clip (slab through the density around the center)
//   shift+scroll   zoom (kept as an escape hatch)
// Future settings can add other profiles; this is the default.

const B = ButtonsType;
const M = ModifiersKeys;
const T = Binding.Trigger;

export const COOT_TRACKBALL_BINDINGS = {
    ...DefaultTrackballBindings, // keep key/gamepad bindings intact
    // plain left drag is rotate, but NOT via Mol*'s trackball (linear, ~2× faster
    // than Coot and never rolls) — wireCootRotate below runs Coot 0.9.8's instead.
    dragRotate: Binding.Empty,
    dragRotateZ: Binding(
        [T(B.Flag.Primary, M.create({ shift: true, control: true }))],
        'Rotate around z-axis (roll)', 'Drag using ${triggers}',
    ),
    dragPan: Binding(
        [T(B.Flag.Auxilary, M.create()), T(B.Flag.Primary, M.create({ control: true }))],
        'Pan', 'Drag using ${triggers}',
    ),
    dragZoom: Binding([T(B.Flag.Secondary, M.create())], 'Zoom', 'Drag using ${triggers}'),
    dragFocus: Binding.Empty,
    dragFocusZoom: Binding.Empty,
    scrollZoom: Binding([T(B.Flag.Auxilary, M.create({ shift: true }))], 'Zoom', 'Scroll using ${triggers}'),
    // plain scroll = clip, implemented in wireScrollClip below (the trackball's
    // own scrollFocus accumulator proved unreliable; direct camera radius
    // updates are deterministic) — keep it Empty here to avoid double handling.
    scrollFocus: Binding.Empty,
    scrollFocusZoom: Binding.Empty,
};

export function applyCootBindings(plugin: PluginContext): void {
    // Bindings are TrackballControls ATTRIBS (construction-time config), not
    // props — setProps silently ignores them; setAttribs is the live setter
    // (Canvas3D.setAttribs → controls.setAttribs → Object.assign).
    plugin.canvas3d?.setAttribs({ trackball: { bindings: COOT_TRACKBALL_BINDINGS } });
    // Negative zoomSpeed flips the drag→zoom direction to match Coot's feel
    // (Mol*'s default is the opposite); shift+scroll zoom flips with it, which
    // keeps the whole zoom gesture family consistent. The PD min/max on this
    // param are UI hints only — runtime accepts the negative value.
    plugin.canvas3d?.setProps({ trackball: { zoomSpeed: -7 } });
}

/** Left-drag rotation with Coot 0.9.8's virtual trackball (cootTrackball.ts):
 *  spherical surface, incremental from the previous pointer position, x and y
 *  normalised by the canvas width and height like Coot's glarea. Mutates the
 *  camera the way Mol*'s own controls do (position/up in place + requestDraw),
 *  so camera.changed still fires and the split-view mirror keeps working.
 *  Returns an unsubscribe. */
export function wireCootRotate(plugin: PluginContext): () => void {
    const canvas3d = plugin.canvas3d;
    const input = canvas3d?.input;
    if (!canvas3d || !input) return () => undefined;
    const camera = canvas3d.camera;
    let prev: [number, number] | null = null;
    const eye = Vec3(), eyeDir = Vec3(), up = Vec3(), side = Vec3(), axis = Vec3();
    const q = Quat();
    const sub = input.drag.subscribe((e) => {
        const m = e.modifiers;
        if (e.buttons !== B.Flag.Primary || m.shift || m.control || m.alt || m.meta) { prev = null; return; }
        // e.x/e.y are CSS px from the canvas top-left; input.width/height are device px
        const pr = input.pixelRatio || 1;
        const cur = toTrackballCoords(e.x, e.y, input.width / pr, input.height / pr);
        if (e.isStart || !prev) { prev = cur; return; }
        const rot = cootTrackball(prev[0], prev[1], cur[0], cur[1]);
        prev = cur;
        if (!rot) return;
        // screen basis in world space: x right, y up, z toward the viewer
        Vec3.sub(eye, camera.position, camera.target);
        Vec3.normalize(eyeDir, eye);
        Vec3.normalize(up, camera.up);
        Vec3.normalize(side, Vec3.cross(side, up, eyeDir));
        Vec3.scale(axis, side, rot.axis[0]);
        Vec3.scaleAndAdd(axis, axis, up, rot.axis[1]);
        Vec3.scaleAndAdd(axis, axis, eyeDir, rot.axis[2]);
        // the scene turns by +angle about the axis, so the camera turns by the inverse
        Quat.setAxisAngle(q, axis, -rot.angle);
        Vec3.transformQuat(eye, eye, q);
        Vec3.transformQuat(camera.up, camera.up, q);
        Vec3.add(camera.position, camera.target, eye);
        canvas3d.requestDraw();
    });
    const end = input.interactionEnd.subscribe(() => { prev = null; });
    return () => { sub.unsubscribe(); end.unsubscribe(); };
}

/** Plain scroll adjusts the clip slab (Coot-style): shrinks/grows the visible
 *  radius around the camera target so the user can focus where the center is.
 *  Returns an unsubscribe. */
export function wireScrollClip(plugin: PluginContext): () => void {
    const input = plugin.canvas3d?.input;
    if (!input) return () => undefined;
    const sub = input.wheel.subscribe(({ spinY, modifiers }) => {
        // shift+scroll stays zoom (trackball binding)
        if (modifiers.shift || modifiers.control || modifiers.alt || modifiers.meta) return;
        const camera = plugin.canvas3d?.camera;
        if (!camera || !spinY) return;
        const r = camera.state.radius;
        const max = camera.state.radiusMax || r;
        const next = Math.min(max, Math.max(1.5, r * (1 - spinY * 0.08)));
        if (next !== r) camera.setState({ radius: next });
    });
    return () => sub.unsubscribe();
}

/** Coot-style recenter: move the camera target to `center`, preserving
 *  orientation — and distance, unless `distanceA` asks for a specific one
 *  (blob deep-links arrive zoomed to the scene, not at overview distance).
 *  Shared by middle-click and the sequence strip. */
export function recenterCamera(plugin: PluginContext, center: Vec3 | number[], distanceA?: number): void {
    const camera = plugin.canvas3d?.camera;
    if (!camera) return;
    const c = Vec3.create(center[0], center[1], center[2]);
    const { target, position } = camera.state;
    const dir = Vec3.sub(Vec3(), position, target);
    if (distanceA) Vec3.setMagnitude(dir, dir, distanceA);
    camera.setState(
        {
            target: c,
            position: Vec3.add(Vec3(), c, dir),
            // an explicit distance is "frame this spot": clip a coot-like slab
            // around it too, so the point of interest isn't buried in density
            ...(distanceA ? { radius: distanceA * 0.45 } : {}),
        },
        250,
    );
}

/** Mol*'s trackball re-matches drag bindings per event but initializes a
 *  gesture's anchor only on isStart — pressing/releasing a modifier MID-drag
 *  (e.g. Ctrl while rotating) switches rotate→pan against a stale anchor and
 *  the view jumps (measured 18 Å per 10 px). Restart the drag synthetically
 *  when a modifier toggles while a button is down, so the newly-matched
 *  gesture starts from the current pointer position. */
export function wireModifierDragRestart(el: HTMLElement): () => void {
    let buttons = 0;
    let last: { x: number; y: number } | null = null;
    const down = (e: MouseEvent) => { buttons = e.buttons; last = { x: e.clientX, y: e.clientY }; };
    const move = (e: MouseEvent) => { if (e.buttons) { buttons = e.buttons; last = { x: e.clientX, y: e.clientY }; } };
    const up = () => { buttons = 0; last = null; };
    const restart = (e: KeyboardEvent) => {
        if (!buttons || !last) return;
        if (!['Control', 'Shift', 'Alt', 'Meta'].includes(e.key)) return;
        const mods = { ctrlKey: e.ctrlKey, shiftKey: e.shiftKey, altKey: e.altKey, metaKey: e.metaKey };
        const base = { bubbles: true, clientX: last.x, clientY: last.y, ...mods };
        // primary button of the held combination — enough for our bindings.
        // Mol*'s InputObserver listens to MOUSE events (not pointer events).
        const button = buttons & 4 ? 1 : buttons & 2 ? 2 : 0;
        el.dispatchEvent(new MouseEvent('mouseup', { ...base, button, buttons: 0 }));
        el.dispatchEvent(new MouseEvent('mousedown', { ...base, button, buttons }));
    };
    el.addEventListener('mousedown', down);
    window.addEventListener('mousemove', move);
    window.addEventListener('mouseup', up);
    window.addEventListener('keydown', restart);
    window.addEventListener('keyup', restart);
    return () => {
        el.removeEventListener('mousedown', down);
        window.removeEventListener('mousemove', move);
        window.removeEventListener('mouseup', up);
        window.removeEventListener('keydown', restart);
        window.removeEventListener('keyup', restart);
    };
}

/** Middle-click recenters the view on the clicked residue, Coot-style: the
 *  camera target moves, orientation and distance stay. Returns an unsubscribe. */
export function wireMiddleClickRecenter(plugin: PluginContext): () => void {
    const sub = plugin.behaviors.interaction.click.subscribe((e) => {
        if (!(e.button & B.Flag.Auxilary)) return;
        let loci = e.current?.loci;
        if (!loci || Loci.isEmpty(loci)) return;
        if (StructureElement.Loci.is(loci)) {
            loci = StructureElement.Loci.extendToWholeResidues(loci);
        }
        const sphere = Loci.getBoundingSphere(loci);
        if (!sphere) return;
        recenterCamera(plugin, sphere.center);
    });
    return () => sub.unsubscribe();
}
