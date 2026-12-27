// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <QDialog>

// Modeless cheat sheet of the mouse (and mouse-modifying key) shortcuts of the viewer.
class JFJochMouseShortcutsWindow : public QDialog {
    Q_OBJECT
public:
    explicit JFJochMouseShortcutsWindow(QWidget *parent = nullptr);
};
