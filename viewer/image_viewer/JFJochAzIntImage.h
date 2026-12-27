// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once


#include <QWidget>
#include <QImage>
#include <QLabel>

#include <vector>

#include "JFJochImage.h"
#include "../../reader/JFJochReaderImage.h"

class JFJochAzIntImage : public JFJochImage {
    Q_OBJECT

    bool auto_range = true;
    float range_min = 0.0f;
    float range_max = 1.0f;
    std::shared_ptr<const JFJochReaderImage> image;

    void mouseHover(const QPointF &scenePos, Qt::KeyboardModifiers modifiers) override;
    void Clear();
    void mouseDoubleClickEvent(QMouseEvent *event) override;
signals:
    void zoomOnBin(QPointF pos);
public slots:
    void imageLoaded(std::shared_ptr<const JFJochReaderImage> image);
public:
    explicit JFJochAzIntImage(QWidget *parent = nullptr);

    void SetRangeAuto();
    void SetRange(float min_val, float max_val);
};


