/*
 * SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
 * SPDX-License-Identifier: GPL-3.0-only
 */

import {useCallback, useEffect, useState} from "react";
import {createTheme, PaletteMode} from "@mui/material";
import {indigo, lime} from "@mui/material/colors";

// The app's theme in its two modes: indigo and lime in both, on white by day and on a navy stage by night.
// The mode follows the system until the switch in the top bar sets it; the choice is kept per browser.

const KEY = "jfjoch-colour-mode";

const systemMode = (): PaletteMode =>
    window.matchMedia?.("(prefers-color-scheme: dark)").matches ? "dark" : "light";

function storedMode(): PaletteMode | undefined {
    try {
        const v = localStorage.getItem(KEY);
        return v === "light" || v === "dark" ? v : undefined;
    } catch {
        return undefined;
    }
}

export function useColourMode(): [PaletteMode, () => void] {
    const [mode, setMode] = useState<PaletteMode>(() => storedMode() ?? systemMode());
    // follow the system while nothing was chosen
    useEffect(() => {
        const media = window.matchMedia?.("(prefers-color-scheme: dark)");
        if (!media)
            return;
        const follow = () => { if (storedMode() === undefined) setMode(systemMode()); };
        media.addEventListener("change", follow);
        return () => media.removeEventListener("change", follow);
    }, []);
    const toggle = useCallback(() => setMode(m => {
        const next = m === "dark" ? "light" : "dark";
        try { localStorage.setItem(KEY, next); } catch { /* private window */ }
        return next;
    }), []);
    return [mode, toggle];
}

// The semantic colours - good, attention, serious - differ in lightness as well as hue and always come with
// an icon or a word, so they read without the hue too. Dark mode lifts every colour one step so it keeps its
// contrast on the navy; nothing is simply inverted.
export const SEMANTIC = {
    light: {ok: "#2e9e6b", attention: "#e08a00", serious: "#d7263d"},
    dark: {ok: "#4ecb8d", attention: "#ffb347", serious: "#ff6b6b"},
};

export function makeTheme(mode: PaletteMode) {
    const dark = mode === "dark";
    const sem = SEMANTIC[mode];
    return createTheme({
        palette: {
            mode,
            primary: dark ? {main: indigo[300], light: indigo[200], dark: indigo[400]} : indigo,
            secondary: dark ? {main: lime[400], light: lime[300], dark: lime[600]} : lime,
            success: {main: sem.ok},
            warning: {main: sem.attention},
            error: {main: sem.serious},
            ...(dark && {
                background: {default: "#0f1324", paper: "#171d33"},
                text: {primary: "#e9edf7", secondary: "#9aa5c4", disabled: "#596483"},
                divider: "rgba(154,165,196,.2)",
            }),
        },
        // Slightly rounder corners than the MUI default (4px) give panels, inputs and
        // buttons a softer, more modern feel without changing any component's behaviour.
        shape: {borderRadius: 8},
        components: {
            // the indigo top bar in both modes: a deeper indigo at night, where the light primary would wash it out
            MuiAppBar: {styleOverrides: {root: dark ? {backgroundColor: indigo[800], color: "#fff"} : {}}},
        },
    });
}

// The drawer's own two colours: pale indigo by day that echoes the top bar without repeating it, a
// shade above the page at night; the selected entry a step stronger, with the lime accent on its edge.
export const drawerColours = (mode: PaletteMode) => mode === "dark"
    ? {bg: "#141a30", selected: "rgba(121,134,203,.18)"}
    : {bg: indigo[50], selected: indigo[100]};
