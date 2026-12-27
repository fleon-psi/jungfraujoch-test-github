// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <QDialog>

// Modeless window showing the third-party license texts (from :/third_party_licenses.html).
class JFJochLicenseWindow : public QDialog {
    Q_OBJECT
public:
    explicit JFJochLicenseWindow(QWidget *parent = nullptr);
};
