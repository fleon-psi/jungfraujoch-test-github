/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-FileCopyrightText: 1993, 1994 Silicon Graphics, Inc.
 * SPDX-License-Identifier: GPL-3.0-only AND GPL-3.0-or-later AND LicenseRef-SGI-trackball
 *
 * The trackball follows SGI's trackball.c (Gavin Bell; original code by David M. Ciemiewicz, Mark Grossman,
 * Henry Moreton and Paul Haeberli) as Coot carries it in src/graphics-info-trackball.cc
 * (https://github.com/pemsley/coot, Paul Emsley, GNU GPL version 3 or later).
 * (c) Copyright 1993, 1994, Silicon Graphics, Inc. ALL RIGHTS RESERVED. Permission to use, copy, modify,
 * and distribute this software for any purpose and without fee is hereby granted, provided that the above
 * copyright notice appear in all copies and that both the copyright notice and this permission notice appear
 * in supporting documentation, and that the name of Silicon Graphics, Inc. not be used in advertising or
 * publicity pertaining to distribution of the software without specific, written prior permission.
 * The full notice, with its warranty disclaimer, is in licenses/sgi-trackball.txt.
 */

// Adapted from aaredb (gitea.psi.ch/mx/aaredb, the PSI MX group's own code), frontend/src/components/Structure/molstar/cootTrackball.ts at 8ece2c2.
// Virtual trackball after Chen, Mountford & Sellen (1988) Computer Graphics 22(4), 121-129.
// Coot 0.9.8's virtual trackball — a port of the SGI trackball.c call Coot made
// on every mouse-motion event (globjects.cc, glarea_motion_notify): spherical
// surface, trackball_size 0.8, incremental from the previous pointer position.
// Coot 1.x kept the very same code but defaults to a "flat" surface
// (trackball_size 12.8, graphics-info-statics.cc), which is near-linear, about
// twice as fast per pixel and never rolls — that is what makes new Coot feel
// different. This module is the old feel.
//
// Coordinates are Coot's: x, y in [-1, 1] with (0, 0) at the window centre and
// +y up; x is normalised by the width and y by the height, so on a wide window a
// vertical drag turns more per pixel than a horizontal one — exactly like Coot.

export const COOT_TRACKBALL_SIZE = 0.8;

export type TrackballRotation = {
    /** unit axis in screen space: x right, y up, z toward the viewer */
    axis: [number, number, number];
    /** radians; the scene turns by this about `axis` (the near face follows the pointer) */
    angle: number;
};

/** Coot's window → trackball mapping for a pointer at (x, y) CSS px from the top-left. */
export function toTrackballCoords(x: number, y: number, width: number, height: number): [number, number] {
    return [(2 * x - width) / width, (height - 2 * y) / height];
}

/** SGI's tb_project_to_sphere: a sphere of radius r out to r/√2, then a
 *  hyperbolic sheet, so the surface never ends at the window edge. */
export function projectToSphere(r: number, x: number, y: number): number {
    const d = Math.hypot(x, y);
    const t = r * Math.SQRT1_2;
    return d < t ? Math.sqrt(r * r - d * d) : (t * t) / d;
}

/** The scene rotation for a pointer move p1 → p2. Returns null when the pointer
 *  did not move. Angle = 2·asin(|p1 − p2|·(size − 0.3)/size), clamped, as in
 *  Coot's trackball() with its d_mult fudge. */
export function cootTrackball(
    p1x: number, p1y: number, p2x: number, p2y: number, size = COOT_TRACKBALL_SIZE,
): TrackballRotation | null {
    if (p1x === p2x && p1y === p2y) return null;
    const p1z = projectToSphere(size, p1x, p1y);
    const p2z = projectToSphere(size, p2x, p2y);
    // p1 × p2: for a rightward drag from the centre this is +y, and turning the
    // scene about +y by a positive angle moves its near face to the right.
    const ax = p1y * p2z - p1z * p2y;
    const ay = p1z * p2x - p1x * p2z;
    const az = p1x * p2y - p1y * p2x;
    const len = Math.hypot(ax, ay, az);
    if (!len) return null;
    const d = Math.hypot(p1x - p2x, p1y - p2y, p1z - p2z);
    const t = Math.max(-1, Math.min(1, (d * (size - 0.3)) / size));
    return { axis: [ax / len, ay / len, az / len], angle: 2 * Math.asin(t) };
}
