/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {PaletteMode} from "@mui/material";
import {indigo, lime} from "@mui/material/colors";
import {SEMANTIC} from "./theme";

// The colours of the Rugnux live page, one set per mode, all drawn from the app's indigo and lime:
//  - the two phases: collecting is lime (the detector's colour everywhere in the app), processing is indigo;
//  - the three verdicts: the theme's success / warning / error (SEMANTIC in theme.ts);
//  - the kinds of step: Okabe-Ito, which stays apart for colour-blind readers; its blue is lightened at night;
//  - the plot traces, in the order a panel uses them: indigo, vermillion, bluish green, pink - again Okabe-Ito
//    apart from the indigo, which is the brand's; and the bands of frames the merge rejected (red) or
//    downgraded (amber), translucent so the traces stay readable through them.

export type LivePalette = {
    collecting: string;        // the detector's colour, as a label or an edge
    collectingFill: string;    // the same as a bar
    processing: string;
    ok: string;
    attention: string;
    serious: string;
    // the surfaces of the stage: the panel the image and plots sit in, the progress tracks, the plot grid
    panel: string;
    track: string;
    grid: string;
    kinds: Record<string, string>;
    spare: string[];
    traces: string[];
    bands: {rejected: string, downgraded: string};
};

const KINDS_LIGHT: Record<string, string> = {
    Pre: "#56B4E9", Spots: "#E69F00", Idx: "#F0E442", Int: "#0072B2", GPU: "#0072B2", Scale: "#009E73",
    Merge: "#009E73", MR: "#CC79A7", Ref: "#D55E00", Out: "#8E8E8E",
};
const KINDS_DARK: Record<string, string> = {...KINDS_LIGHT, Int: "#3C8DD6", GPU: "#3C8DD6", Out: "#9E9E9E"};

export function livePalette(mode: PaletteMode): LivePalette {
    const sem = SEMANTIC[mode];
    if (mode === "dark")
        return {
            collecting: lime[400], collectingFill: lime[700], processing: indigo[300], ...sem,
            panel: "rgba(255,255,255,.04)", track: "rgba(255,255,255,.08)", grid: "rgba(255,255,255,.1)",
            kinds: KINDS_DARK, spare: ["#8DD3C7", "#BEBADA", "#FB8072", "#FDB462", "#B3DE69"],
            traces: [indigo[300], "#FF8A50", "#3EC9A0", "#E4A0CF"],
            bands: {rejected: "rgba(255,107,107,.22)", downgraded: "rgba(255,179,71,.2)"},
        };
    return {
        collecting: lime[800], collectingFill: lime[500], processing: indigo[500], ...sem,
        panel: "rgba(63,81,181,.04)", track: "rgba(63,81,181,.1)", grid: "#e6e8f0",
        kinds: KINDS_LIGHT, spare: ["#66C2A5", "#8DA0CB", "#FC8D62", "#E5C494", "#A6D854"],
        traces: [indigo[500], "#D55E00", "#009E73", "#CC79A7"],
        bands: {rejected: "rgba(215,38,61,.16)", downgraded: "rgba(224,138,0,.16)"},
    };
}

// dark or light ink on a colour
export const inkOn = (hex: string) => {
    const [r, g, b] = [1, 3, 5].map(i => parseInt(hex.slice(i, i + 2), 16));
    return 0.299 * r + 0.587 * g + 0.114 * b > 150 ? "rgba(0,0,0,.85)" : "#fff";
};
