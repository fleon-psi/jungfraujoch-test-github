// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <string>
#include <vector>

// The papers to cite for the programs, in one place: the console banner, the report and the mmCIF
// _citation records are all built from these. docs/PUBLICATIONS.md and CITATION.cff state the same.
struct Citation {
    std::string id;                    // _citation.id
    std::string title;
    std::string journal;               // _citation.journal_abbrev
    std::string volume;                // empty for a preprint
    std::string page_first;
    std::string page_last;
    int year;
    std::string doi;
    std::vector<std::string> authors;  // "Surname, I.", ASCII as CIF 1.1 asks
};

inline const Citation RUGNUX_PAPER{
        .id = "rugnux",
        .title = "Rugnux: from diffraction images to structure at synchrotrons and XFELs in one program",
        .journal = "bioRxiv",
        .year = 2026,
        .doi = "10.64898/2026.10.24.761522",
        .authors = {"Leonarski, F.", "Wang, M."}};

inline const Citation JUNGFRAUJOCH_PAPER{
        .id = "jungfraujoch",
        .title = "Jungfraujoch: hardware-accelerated data-acquisition system for kilohertz pixel-array "
                 "X-ray detectors",
        .journal = "J. Synchrotron Rad.",
        .volume = "30",
        .page_first = "227",
        .page_last = "234",
        .year = 2023,
        .doi = "10.1107/S1600577522010268",
        .authors = {"Leonarski, F.", "Bruckner, M.", "Lopez-Cuenca, C.", "Mozzanica, A.", "Stadler, H.-C.",
                    "Matej, Z.", "Castellane, A.", "Mesnet, B.", "Wojdyla, J.", "Schmitt, B.", "Wang, M."}};

// What to cite, in one line that fits the 78-column console with its leading blank: printed by the
// CLI at startup.
inline const std::string RUGNUX_CITATION = "Please cite: Leonarski & Wang (" + std::to_string(RUGNUX_PAPER.year)
        + "), " + RUGNUX_PAPER.journal + ", doi:" + RUGNUX_PAPER.doi;

// The same reference in full, for the report, which has the room: the title is RUGNUX_PAPER's, broken
// to fit the report's width.
inline const std::string RUGNUX_REFERENCE =
        "If you find rugnux useful, please cite: F. Leonarski and M. Wang, \"Rugnux: from\n"
        "diffraction images to structure at synchrotrons and XFELs in one program\" ("
        + std::to_string(RUGNUX_PAPER.year) + "),\n" + RUGNUX_PAPER.journal + ", https://doi.org/" + RUGNUX_PAPER.doi;
