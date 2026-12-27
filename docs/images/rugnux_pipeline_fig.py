#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
# SPDX-License-Identifier: GPL-3.0-only
"""Extended Data Fig. 1 — Rugnux pipeline, per-image loop vs whole-dataset steps (minimal-text version)."""

# Two figures in one style: the rotation path (rugnux_pipeline.svg) and the stills path
# (rugnux_pipeline_stills.svg), both written next to this script.

import os

W, H = 1600, 990
BLUE, TEAL, PURPLE, ORANGE, INK = "#2F6FDE", "#1A8A7D", "#8E44AD", "#E8740C", "#222222"
PANEL_FILL, PANEL_STROKE = "#EEF3FC", "#B9CBEF"
GPU_BG, TEST_BG, METAL_BG, AD_BG = "#2F6FDE", "#1DB38B", "#555555", "#B7791F"
GREY = "#6B6B6B"

out = []
def a(s): out.append(s)

def start():
    out.clear()
    a(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" '
      f'font-family="Helvetica, Arial, sans-serif">')
    a('<defs>'
      '<marker id="arr" markerWidth="10" markerHeight="10" refX="8" refY="5" orient="auto" markerUnits="userSpaceOnUse">'
      '<path d="M0,0 L10,5 L0,10 z" fill="#555"/></marker>'
      '</defs>')
    a(f'<rect width="{W}" height="{H}" fill="white"/>')

def finish(name):
    a('</svg>')
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), name), "w").write("\n".join(out))

def badge(x, y, w, bg, text):
    a(f'<rect x="{x}" y="{y}" width="{w}" height="20" rx="4" fill="{bg}"/>')
    a(f'<text x="{x+w/2}" y="{y+15}" text-anchor="middle" font-size="13" font-weight="bold" fill="white">{text}</text>')

BADGES = [("tested", 62, TEST_BG), ("autodiff", 68, AD_BG), ("Metal", 52, METAL_BG), ("CUDA", 52, GPU_BG)]

def box(x, y, w, h, title, body, color, gpu=False, tested=False, metal=False, autodiff=False, dashed=False, ts=20, bs=15):
    dash = ' stroke-dasharray="9,6"' if dashed else ''
    a(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="12" ry="12" fill="white" stroke="{color}" stroke-width="3"{dash}/>')
    a(f'<text x="{x+w/2}" y="{y+32}" text-anchor="middle" font-size="{ts}" font-weight="bold" fill="{color}">{title}</text>')
    if body:
        lines = body if isinstance(body, list) else [body]
        for i, ln in enumerate(lines):
            a(f'<text x="{x+w/2}" y="{y+58+i*19}" text-anchor="middle" font-size="{bs}" fill="{INK}">{ln}</text>')
    bx = x + w - 10
    for (text, bw, bg), on in zip(BADGES, (tested, autodiff, metal, gpu)):
        if on:
            bx -= bw
            badge(bx, y+h-28, bw, bg, text)
            bx -= 8

def path(d, dashed=False):
    dash = ' stroke-dasharray="8,6"' if dashed else ''
    a(f'<path d="{d}" fill="none" stroke="#555" stroke-width="2.2"{dash} marker-end="url(#arr)"/>')

def label(x, y, text, anchor="middle", size=14):
    a(f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-size="{size}" fill="{GREY}" font-style="italic">{text}</text>')

def panel(x0, x1, y0, y1, tx):
    a(f'<rect x="{x0}" y="{y0}" width="{x1-x0}" height="{y1-y0}" rx="18" fill="{PANEL_FILL}" stroke="{PANEL_STROKE}" stroke-width="2"/>')
    a(f'<text x="{tx}" y="{y0+32}" font-size="21" font-weight="bold" fill="{BLUE}">Per image<tspan dx="8" font-weight="normal" font-size="16" fill="{GREY}">(independent)</tspan></text>')

def legend():
    LY = H-40
    lx = 60
    for text, bw, bg, desc, step in [("CUDA", 52, GPU_BG, "CUDA kernel when a GPU is present", 330),
                                     ("Metal", 52, METAL_BG, "also an Apple Metal kernel", 280),
                                     ("autodiff", 68, AD_BG, "derivatives by automatic differentiation", 370),
                                     ("tested", 62, TEST_BG, "accepted only after a test against the data", 0)]:
        badge(lx, LY-14, bw, bg, text)
        a(f'<text x="{lx+bw+12}" y="{LY+1}" font-size="15" fill="{INK}">{desc}</text>')
        lx += step

# ---------- geometry
BW, BH = 220, 105
PY0, PY1 = 300, 660                                 # loop panel
R1Y, R2Y = 350, 520                                 # rows inside panel
LX = 322                                            # loop-return / pass-2 column
IX, IY, IW, IH = 60, 150, 220, 80                   # input
SY = 120                                            # pre-scan row
QY, QBH = 770, BH + 22                              # whole-dataset row
QGAP, QEND = 20, 1560                               # gap between its boxes, right end of the row
OUTY = 710

def dataset_row(merge_p1, symmetry, merge, gpu, ambiguity=False):
    # (title, body, colour, width, keywords) left to right; the model branch is dashed: it decides nothing
    boxes = []
    if ambiguity:
        boxes.append(("Ambiguity", ["crystals reindexed alike:", "from the data, or a", "reference / model"],
                      TEAL, 190, dict(bs=14)))
    boxes += [("Scale &amp; merge (P1)", merge_p1, TEAL, 215, dict(gpu=gpu)),
              ("Symmetry", symmetry, TEAL, 200, dict(tested=True, bs=14)),
              ("Scale &amp; merge", merge, TEAL, 218, dict(gpu=gpu, tested=gpu, bs=14)),
              ("Structure &amp; map", "placement or MR, σA maps", PURPLE, 205,
               dict(gpu=True, metal=True, tested=True, dashed=True, bs=14)),
              ("Refinement", ["restrained ML,", "maps, blobs"], PURPLE, 175,
               dict(gpu=True, tested=True, dashed=True, bs=14)),
              ("Report", "MTZ, mmCIF, maps", ORANGE, 150, {})]
    x = QEND - sum(b[3] for b in boxes) - QGAP * (len(boxes) - 1)
    xs = []
    for title, body, color, w, kw in boxes:
        box(x, QY, w, QBH, title, body, color, **kw)
        xs.append((x, w))
        x += w + QGAP
    for (x0, w0), (x1, _) in zip(xs, xs[1:]):
        path(f"M{x0+w0},{QY+52} L{x1-2},{QY+52}")
    # without a model the merge goes straight to the report
    (mx, mw), (sx, sw), (rx, rw), (ox, ow) = xs[-4], xs[-3], xs[-2], xs[-1]
    path(f"M{mx+mw-40},{QY} L{mx+mw-40},{QY-26} L{ox+40},{QY-26} L{ox+40},{QY-2}")
    label((sx+rx+rw)/2, QY-34, "without a model", size=13)
    label((sx+rx+rw)/2, QY+QBH+22, "with a model only - decides nothing", size=13)
    a(f'<text x="{xs[0][0]+xs[0][1]+12}" y="{QY-30}" font-size="21" font-weight="bold" fill="{TEAL}">Whole dataset</text>')
    return xs[0][0] + 120                           # where the per-image results come in


def rotation():
    start()
    PX0, PX1 = 300, 1090
    C = [360, 610, 860]                             # columns inside panel

    # ---------- loop panel
    panel(PX0, PX1, PY0, PY1, C[0])
    box(C[0], R1Y, BW, BH, "Decode", "bitshuffle/LZ4, CBF", BLUE, gpu=True)
    box(C[1], R1Y, BW, BH, "Azimuthal profile", "noise, ice rings", BLUE, gpu=True)
    box(C[2], R1Y, BW, BH, "Spot finding", "self-calibrating threshold", BLUE, gpu=True)
    box(C[0], R2Y, BW, BH, "Refine", "beam centre, orientation", BLUE, autodiff=True)
    box(C[1], R2Y, BW, BH, "Predict", "Ewald crossing, partiality", BLUE, gpu=True)
    box(C[2], R2Y, BW, BH, "Integrate", "2D profile fit", BLUE, gpu=True, metal=True)

    for r in (R1Y, R2Y):
        path(f"M{C[0]+BW},{r+52} L{C[1]-2},{r+52}")
        path(f"M{C[1]+BW},{r+52} L{C[2]-2},{r+52}")

    # loop return: Integrate bottom -> panel bottom bus -> left column -> Decode left edge
    path(f"M{C[2]+90},{R2Y+BH} L{C[2]+90},{PY1-22} L{LX},{PY1-22} L{LX},{R1Y+52} L{C[0]-2},{R1Y+52}")

    # ---------- Input
    box(IX, IY, IW, IH, "Input", "live, HDF5, CBF, SMV, marCCD", INK, bs=14)

    # ---------- Pre-scan
    SX = 560
    box(SX, SY, 240, BH+22, "Pre-scan", ["beam-stop shadow, beam centre,", "spot widths"], TEAL, gpu=True, tested=True)

    path(f"M{IX+IW},{IY+40} L{SX-2},{IY+40}")
    label((IX+IW+SX)/2, IY+32, "frame sample", size=13)
    path(f"M{IX+IW/2},{IY+IH} L{IX+IW/2},{IY+IH+40} L{C[0]+110},{IY+IH+40} L{C[0]+110},{PY0-2}")
    label(LX+12, IY+IH+32, "every frame", anchor="start", size=13)
    path(f"M{SX+120},{SY+BH+22} L{SX+120},{PY0-2}")
    label(SX+132, SY+BH+22+28, "masks, spot widths", anchor="start", size=13)

    # ---------- Index and Post-refine
    DX, DW = 1200, 250
    box(DX, R1Y, DW, BH, "Index", "frame sample, 1D FFT", TEAL, gpu=True, autodiff=True, tested=True)
    box(DX, R2Y, DW, BH, "Post-refine", "distance, beam, cell, axis", TEAL, autodiff=True, tested=True)

    # the beam centre the pre-scan measured is a hypothesis: the first pass indexes at both centres
    path(f"M{SX+240},{SY+60} L{DX+DW/2},{SY+60} L{DX+DW/2},{R1Y-2}")
    label((SX+240+DX+DW/2)/2, SY+52, "beam centre", size=13)

    path(f"M{C[2]+BW},{R1Y+40} L{DX-2},{R1Y+40}")
    label((C[2]+BW+DX)/2, R1Y+32, "spots", size=13)
    BUSY = 480
    path(f"M{DX+40},{R1Y+BH} L{DX+40},{BUSY} L{C[0]+110},{BUSY} L{C[0]+110},{R2Y-2}")
    label(DX+52, BUSY-8, "lattice", anchor="start", size=13)
    path(f"M{C[2]+110},{R1Y+BH} L{C[2]+110},{BUSY-2}")

    path(f"M{C[2]+BW},{R2Y+52} L{DX-2},{R2Y+52}")
    label((C[2]+BW+DX)/2, R2Y+44, "pass 1", size=13)

    TOPY = 80
    path(f"M{DX+DW},{R2Y+52} L{DX+DW+40},{R2Y+52} L{DX+DW+40},{TOPY} L{LX},{TOPY} L{LX},{R1Y+50}", dashed=True)
    label(900, TOPY-8, "pass 2, repeated while it gains", size=14)

    # ---------- Whole-dataset chain
    inx = dataset_row("3D combine of partials", "space group, twinning, tNCS",
                      ["in space group, resolution cut", "decay, absorption, modulation"], gpu=True)
    path(f"M{C[2]+160},{R2Y+BH} L{C[2]+160},{OUTY} L{inx},{OUTY} L{inx},{QY-2}")
    label(inx+15, OUTY-8, "pass 2, or pass 1 if it merges better", anchor="start", size=13)

    legend()
    finish("rugnux_pipeline.svg")


def stills():
    start()
    PX0, PX1 = 300, 1340
    C = [360, 610, 860, 1110]                       # columns inside panel

    # ---------- loop panel: the first row left to right, the second back right to left
    panel(PX0, PX1, PY0, PY1, C[0])
    box(C[0], R1Y, BW, BH, "Decode", "bitshuffle/LZ4, CBF", BLUE, gpu=True)
    box(C[1], R1Y, BW, BH, "Azimuthal profile", "noise per ring", BLUE, gpu=True)
    box(C[2], R1Y, BW, BH, "Spot finding", "self-calibrating threshold", BLUE, gpu=True)
    box(C[3], R1Y, BW, BH, "Index", "1D FFT, or ffbidx with a cell", BLUE, gpu=True, tested=True, bs=14)
    box(C[3], R2Y, BW, BH, "Refine", "beam, orientation, cell", BLUE, autodiff=True)
    box(C[2], R2Y, BW, BH, "Predict", "excitation-error cutoff", BLUE, gpu=True)
    box(C[1], R2Y, BW, BH, "Integrate", "2D profile fit", BLUE, gpu=True, metal=True)

    for i in range(3):
        path(f"M{C[i]+BW},{R1Y+52} L{C[i+1]-2},{R1Y+52}")
    path(f"M{C[3]+BW/2},{R1Y+BH} L{C[3]+BW/2},{R2Y-2}")
    path(f"M{C[3]},{R2Y+52} L{C[2]+BW+2},{R2Y+52}")
    path(f"M{C[2]},{R2Y+52} L{C[1]+BW+2},{R2Y+52}")


    # ---------- Input, geometry refinement, pre-scan
    box(IX, IY, IW, IH, "Input", "HDF5, CXI, XTC, CBF, SMV", INK, bs=14)
    GX, SX = 560, 900
    box(GX, SY, 240, BH+22, "Geometry", ["beam centre from the frames;", "with a cell: distance, panels"], TEAL, autodiff=True)
    box(SX, SY, 240, BH+22, "Pre-scan", ["beam-stop shadow,", "bad pixels, saturation"], TEAL, gpu=True)

    path(f"M{IX+IW},{IY+40} L{GX-2},{IY+40}")
    label((IX+IW+GX)/2, IY+32, "strong frames", size=13)
    path(f"M{GX+240},{IY+40} L{SX-2},{IY+40}")
    path(f"M{IX+IW/2},{IY+IH} L{IX+IW/2},{IY+IH+40} L{C[0]+110},{IY+IH+40} L{C[0]+110},{PY0-2}")
    label(LX+12, IY+IH+32, "every frame", anchor="start", size=13)
    path(f"M{GX+120},{SY+BH+22} L{GX+120},{PY0-2}")
    label(GX+132, SY+BH+22+28, "geometry", anchor="start", size=13)
    path(f"M{SX+120},{SY+BH+22} L{SX+120},{PY0-2}")
    label(SX+132, SY+BH+22+28, "masks", anchor="start", size=13)

    # ---------- Whole-dataset chain
    inx = dataset_row(["consensus cell, crystal form,", "per-image scale"], "space group, twinning, tNCS",
                      ["in space group, resolution cut", "partiality, error model"], gpu=False, ambiguity=True)
    path(f"M{C[1]+110},{R2Y+BH} L{C[1]+110},{OUTY} L{inx},{OUTY} L{inx},{QY-2}")
    label(inx+15, OUTY-8, "every crystal", anchor="start", size=13)

    legend()
    finish("rugnux_pipeline_stills.svg")


rotation()
stills()
print("ok")
