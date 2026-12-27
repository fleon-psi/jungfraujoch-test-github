// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <QWidget>
#include <QButtonGroup>
#include <QRadioButton>
#include <QLineEdit>

#include "../image_viewer/JFJochDiffractionImage.h"


class ResolutionRingWidget : public QWidget {
    Q_OBJECT

    QRadioButton *auto_button;
    QRadioButton *est_button;
    QRadioButton *manual_button;
    QRadioButton *none_button;
    QRadioButton *ice_rings_button;

    QButtonGroup *button_group;
    QLineEdit *res_rings_edit = nullptr;

public:
    explicit ResolutionRingWidget(QWidget *parent = nullptr);

signals:
    void ringModeSet(JFJochDiffractionImage::RingMode mode);
    void resRingsSet(QVector<float> v);
public slots:
    void setRings(const QVector<float> &v);
    void setRingMode(JFJochDiffractionImage::RingMode mode);

private slots:
    void editingFinished();
    void autoButtonClicked();
    void estButtonClicked();
    void manualButtonClicked();
    void noneButtonClicked();
    void iceRingsButtonClicked();
};


