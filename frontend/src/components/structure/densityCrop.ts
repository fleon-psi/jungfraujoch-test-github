/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

// The density preparation of aaredb's density worker (gitea.psi.ch/mx/aaredb, the PSI MX group's own code,
// frontend/public/structure-worker/density-worker.js at 8ece2c2): crop the periodic map to the model's box plus a
// margin, carve it around the atoms, encode as CCP4 with the full cell's mean and RMS. aaredb computes
// the full-cell map from an MTZ with gemmi wasm; here the broker serves it (/rugnux/map.ccp4), so it is first read
// back into aaredb's full-cell z-fastest grid (fullCellFromCcp4).

export interface ComputedMap {
    name: string;
    ccp4: ArrayBuffer;
    rmsd: number;
    mean: number;
    dims: [number, number, number];
}

export interface Cell { a: number; b: number; c: number; alpha: number; beta: number; gamma: number }

export interface CropBox {
    min: number[];
    max: number[];
    marginA: number;
}

export interface FullCellMap {
    data: Float32Array;   // value(u,v,w) = data[w + nz*(v + ny*u)]
    n: [number, number, number];
    cell: Cell;
    mean: number;
    rms: number;
}

// The broker's CCP4 map (any axis order, any start, at least one period along each axis, mean and RMS of the
// whole cell in the header) as the full periodic cell.
export function fullCellFromCcp4(bytes: ArrayBuffer): FullCellMap {
    const i32 = new Int32Array(bytes, 0, 256);
    const f32 = new Float32Array(bytes, 0, 256);
    const count = [i32[0], i32[1], i32[2]];             // NC NR NS
    const start = [i32[4], i32[5], i32[6]];
    const n: [number, number, number] = [i32[7], i32[8], i32[9]];   // MX MY MZ
    const axis = [i32[16] - 1, i32[17] - 1, i32[18] - 1];           // MAPC MAPR MAPS -> x/y/z
    const values = new Float32Array(bytes, 1024 + i32[23], count[0] * count[1] * count[2]);
    const data = new Float32Array(n[0] * n[1] * n[2]);
    const wrap = (i: number, nn: number) => ((i % nn) + nn) % nn;
    const g = [0, 0, 0];
    let p = 0;
    for (let s = 0; s < count[2]; s++)
        for (let r = 0; r < count[1]; r++)
            for (let c = 0; c < count[0]; c++) {
                g[axis[0]] = wrap(start[0] + c, n[axis[0]]);
                g[axis[1]] = wrap(start[1] + r, n[axis[1]]);
                g[axis[2]] = wrap(start[2] + s, n[axis[2]]);
                data[g[2] + n[2] * (g[1] + n[1] * g[0])] = values[p++];
            }
    return {
        data, n,
        cell: {a: f32[10], b: f32[11], c: f32[12], alpha: f32[13], beta: f32[14], gamma: f32[15]},
        mean: f32[21], rms: f32[54],
    };
}

function encodeCcp4(data: Float32Array, dims: number[], start: number[], full: number[], cell: Cell,
                    mean: number, rms: number): ArrayBuffer {
    // dims/start are [x,y,z] grid extents/origins of the (possibly cropped)
    // block; full = full-cell sampling counts.
    const nx = dims[0], ny = dims[1], nz = dims[2];
    const header = new ArrayBuffer(1024);
    const i32 = new Int32Array(header);
    const f32 = new Float32Array(header);
    i32[0] = nz; i32[1] = ny; i32[2] = nx;   // NC NR NS (cols=Z fastest)
    i32[3] = 2;                              // MODE 2 = float32
    i32[4] = start[2]; i32[5] = start[1]; i32[6] = start[0]; // NCSTART NRSTART NSSTART
    i32[7] = full[0]; i32[8] = full[1]; i32[9] = full[2];    // MX MY MZ (full-cell sampling)
    f32[10] = cell.a; f32[11] = cell.b; f32[12] = cell.c;
    f32[13] = cell.alpha; f32[14] = cell.beta; f32[15] = cell.gamma;
    i32[16] = 3; i32[17] = 2; i32[18] = 1;   // MAPC MAPR MAPS
    let mn = Infinity, mx = -Infinity;
    for (let i = 0; i < data.length; i++) {
        const v = data[i];
        if (v < mn) mn = v;
        if (v > mx) mx = v;
    }
    f32[19] = mn; f32[20] = mx; f32[21] = mean; // DMIN DMAX DMEAN
    i32[22] = 1; i32[23] = 0;                   // ISPG=P1 NSYMBT=0
    const u8 = new Uint8Array(header);
    u8[208] = 0x4d; u8[209] = 0x41; u8[210] = 0x50; u8[211] = 0x20; // 'MAP '
    u8[212] = 0x44; u8[213] = 0x41; u8[214] = 0x00; u8[215] = 0x00; // machst LE
    f32[54] = rms;                              // RMS
    i32[55] = 0;                                // NLABL
    const out = new ArrayBuffer(1024 + data.length * 4);
    new Uint8Array(out).set(u8, 0);
    new Float32Array(out, 1024).set(data);
    return out;
}

/* Fractionalization matrix (upper-triangular inverse of the standard
 * orthogonalization: a along x, b in the xy-plane). */
function fracMatrix(cell: Cell) {
    const d = Math.PI / 180;
    const ca = Math.cos(cell.alpha * d), cb = Math.cos(cell.beta * d);
    const cg = Math.cos(cell.gamma * d), sg = Math.sin(cell.gamma * d);
    const ax = cell.a, bx = cell.b * cg, by = cell.b * sg;
    const cx = cell.c * cb, cy = cell.c * (ca - cb * cg) / sg;
    const cz = Math.sqrt(Math.max(0, cell.c * cell.c - cx * cx - cy * cy));
    return {
        m00: 1 / ax, m01: -bx / (ax * by), m02: (bx * cy - by * cx) / (ax * by * cz),
        m11: 1 / by, m12: -cy / (by * cz),
        m22: 1 / cz,
    };
}

function toFrac(M: ReturnType<typeof fracMatrix>, x: number, y: number, z: number) {
    return [
        M.m00 * x + M.m01 * y + M.m02 * z,
        M.m11 * y + M.m12 * z,
        M.m22 * z,
    ];
}

/* Resample the periodic full-cell grid over the model's bounding box (+margin).
 * The FFT grid covers exactly one unit cell, but a refined model routinely
 * sits partly OUTSIDE the [0,1) box — without this wrap-around crop the mesh
 * renders as a displaced cell-shaped block next to the model. Returns
 * { data, start: [i0,j0,k0], dims: [ni,nj,nk] } in grid indices (x,y,z axes). */
function cropToBox(data: Float32Array, nx: number, ny: number, nz: number, cell: Cell, box: CropBox) {
    const M = fracMatrix(cell);
    const m = box.marginA;
    const lo = [Infinity, Infinity, Infinity], hi = [-Infinity, -Infinity, -Infinity];
    for (let corner = 0; corner < 8; corner++) {
        const x = (corner & 1 ? box.max[0] + m : box.min[0] - m);
        const y = (corner & 2 ? box.max[1] + m : box.min[1] - m);
        const z = (corner & 4 ? box.max[2] + m : box.min[2] - m);
        const f = toFrac(M, x, y, z);
        for (let t = 0; t < 3; t++) {
            if (f[t] < lo[t]) lo[t] = f[t];
            if (f[t] > hi[t]) hi[t] = f[t];
        }
    }
    const n = [nx, ny, nz];
    const start: number[] = [], count: number[] = [];
    for (let u = 0; u < 3; u++) {
        const i0 = Math.floor(lo[u] * n[u]) - 1;
        const i1 = Math.ceil(hi[u] * n[u]) + 1;
        // The block is anchored on the MODEL (starts may be negative) and may
        // span MORE than one period: refined models routinely extend across
        // cell boundaries (a real case spans 1.2 cells along a and b), and the
        // map is periodic so repeated samples are correct. Cap at 3 periods as
        // a memory sanity bound.
        const cnt = Math.min(i1 - i0 + 1, 3 * n[u]);
        start.push(i0);
        count.push(cnt);
    }
    const wrap = (i: number, nn: number) => ((i % nn) + nn) % nn;
    const out = new Float32Array(count[0] * count[1] * count[2]);
    let p = 0;
    // output stays z-fastest to match the full-grid layout
    for (let iu = 0; iu < count[0]; iu++) {
        const gu = wrap(start[0] + iu, nx);
        for (let iv = 0; iv < count[1]; iv++) {
            const gv = wrap(start[1] + iv, ny);
            const rowBase = nz * (gv + ny * gu);
            for (let iw = 0; iw < count[2]; iw++) {
                out[p++] = data[wrap(start[2] + iw, nz) + rowBase];
            }
        }
    }
    return { data: out, start, dims: count };
}

/* Orthogonalization matrix (fractional -> Cartesian), same convention as
 * fracMatrix (a along x, b in the xy-plane). */
function orthoMatrix(cell: Cell) {
    const d = Math.PI / 180;
    const ca = Math.cos(cell.alpha * d), cb = Math.cos(cell.beta * d);
    const cg = Math.cos(cell.gamma * d), sg = Math.sin(cell.gamma * d);
    const cx = cell.c * cb;
    const cy = cell.c * (ca - cb * cg) / sg;
    const cz = Math.sqrt(Math.max(0, cell.c * cell.c - cx * cx - cy * cy));
    return { ax: cell.a, bx: cell.b * cg, by: cell.b * sg, cx, cy, cz };
}

/* Carve: zero all block values farther than radiusA from every model atom, so
 * the mesh hugs the model instead of filling the whole crop box (the classic
 * carved map — also a large triangle-count win). Atoms come as a flat xyz
 * Float32Array in Cartesian Å. Masked values become exactly 0, which crosses
 * neither a positive nor a negative iso level. */
function carveBlock(block: Float32Array, start: number[], dims: number[], n: number[], cell: Cell,
                    atoms: Float32Array, radiusA: number) {
    const M = fracMatrix(cell);
    const O = orthoMatrix(cell);
    const mask = new Uint8Array(block.length);
    const stepR = [
        Math.ceil(radiusA / (cell.a / n[0])) + 1,
        Math.ceil(radiusA / (cell.b / n[1])) + 1,
        Math.ceil(radiusA / (cell.c / n[2])) + 1,
    ];
    const r2 = radiusA * radiusA;
    for (let a = 0; a < atoms.length; a += 3) {
        const x = atoms[a], y = atoms[a + 1], z = atoms[a + 2];
        const f = toFrac(M, x, y, z);
        const gi = [f[0] * n[0] - start[0], f[1] * n[1] - start[1], f[2] * n[2] - start[2]];
        const lo0 = Math.max(0, Math.floor(gi[0] - stepR[0]));
        const hi0 = Math.min(dims[0] - 1, Math.ceil(gi[0] + stepR[0]));
        const lo1 = Math.max(0, Math.floor(gi[1] - stepR[1]));
        const hi1 = Math.min(dims[1] - 1, Math.ceil(gi[1] + stepR[1]));
        const lo2 = Math.max(0, Math.floor(gi[2] - stepR[2]));
        const hi2 = Math.min(dims[2] - 1, Math.ceil(gi[2] + stepR[2]));
        for (let iu = lo0; iu <= hi0; iu++) {
            const fu = (start[0] + iu) / n[0];
            for (let iv = lo1; iv <= hi1; iv++) {
                const fv = (start[1] + iv) / n[1];
                const rowBase = dims[2] * (iv + dims[1] * iu);
                for (let iw = lo2; iw <= hi2; iw++) {
                    const idx = rowBase + iw;
                    if (mask[idx]) continue;
                    const fw = (start[2] + iw) / n[2];
                    const px = O.ax * fu + O.bx * fv + O.cx * fw;
                    const py = O.by * fv + O.cy * fw;
                    const pz = O.cz * fw;
                    const dx = px - x, dy = py - y, dz = pz - z;
                    if (dx * dx + dy * dy + dz * dz <= r2) mask[idx] = 1;
                }
            }
        }
    }
    for (let i = 0; i < block.length; i++) {
        if (!mask[i]) block[i] = 0;
    }
}

/* One map as the worker's onmessage loop makes it: cropped to `crop`, carved around `carveAtoms`, with the full
 * cell's mean and RMS. aaredb carves the 2Fo-Fc map only; the live page carves the difference maps as well, within
 * the same radius, so what it shows is the density about the model - unmodelled blobs further away are left out. */
export function prepareMap(name: string, full: FullCellMap, crop: CropBox | null, carveAtoms: Float32Array | null,
                           carveRadiusA = 4.5): ComputedMap {
    const [nx, ny, nz] = full.n;
    let data = full.data;
    let start = [0, 0, 0];
    let dims = [nx, ny, nz];
    if (crop) {
        const cropped = cropToBox(data, nx, ny, nz, full.cell, crop);
        data = cropped.data;
        start = cropped.start;
        dims = cropped.dims;
    } else {
        data = data.slice();
    }
    if (carveAtoms)
        carveBlock(data, start, dims, [nx, ny, nz], full.cell, carveAtoms, carveRadiusA);
    const ccp4 = encodeCcp4(data, dims, start, [nx, ny, nz], full.cell, full.mean, full.rms);
    return { name, ccp4, rmsd: full.rms, mean: full.mean, dims: [dims[0], dims[1], dims[2]] };
}
