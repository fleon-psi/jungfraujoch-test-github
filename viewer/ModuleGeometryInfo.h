// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <QMetaType>
#include <QString>

// The module geometry file the user opened and what became of it on the open file, sent from the worker
// to the menu and the status bar. The geometry stays with the viewer until it is cleared: each file opened
// after it takes it where it fits (common/ModuleGeometryHold.h).
struct ModuleGeometryInfo {
    enum class State {
        None,      // no geometry file
        Applied,   // the open file is shown with it
        Held       // kept, not used on the open file (or no file is open): `reason` says why
    };
    State state = State::None;
    QString file;     // path of the geometry file
    QString reason;
};

Q_DECLARE_METATYPE(ModuleGeometryInfo)
