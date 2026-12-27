// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <QDialog>

// Modeless window showing the acknowledgements (from :/ACKNOWLEDGEMENT.md, the same file the
// documentation is built from).
class JFJochAcknowledgementWindow : public QDialog {
    Q_OBJECT
public:
    explicit JFJochAcknowledgementWindow(QWidget *parent = nullptr);
};
