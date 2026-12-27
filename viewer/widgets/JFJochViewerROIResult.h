// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <QWidget>
#include <QLabel>
#include "../../common/JFJochMessages.h"

class JFJochViewerROIResult : public QWidget{
    Q_OBJECT

    QLabel *roi_sum;
    QLabel *roi_mean;
    QLabel *roi_var;
    QLabel *roi_max;
    QLabel *roi_npixel;
    QLabel *roi_masked;
    QLabel *roi_x;
    QLabel *roi_y;
    QLabel *label_1;
    QLabel *label_2;

public slots:
    void SetROIResult(ROIMessage msg);
public:
    JFJochViewerROIResult(QWidget *parent);
};


