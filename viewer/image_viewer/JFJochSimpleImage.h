// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "JFJochImage.h"
#include <QVector>
#include <QColor>
#include <QPointF>
#include <QRect>
#include <QGraphicsTextItem>
#include <vector>
#include <QTimer>

#include "../SimpleImage.h"
#include "../../common/ColorScale.h"

class JFJochSimpleImage : public JFJochImage {
    Q_OBJECT

    std::shared_ptr<const SimpleImage> image_;

    // Prepare image
    template<class T>
    void loadImageInternal(const uint8_t *input);
    void loadImageInternal();

    void mouseHover(const QPointF &scenePos, Qt::KeyboardModifiers modifiers) override;
public:
    explicit JFJochSimpleImage(QWidget *parent = nullptr);
public slots:
    void setImage(std::shared_ptr<const SimpleImage> img);
};
