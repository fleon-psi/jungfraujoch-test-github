// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "JFJochFollowerImage.h"
#include "JFJochImage.h"
#include "../../common/ColorScale.h"

#include <algorithm>
#include <cmath>

#include <QGraphicsScene>
#include <QPainter>
#include <QWheelEvent>

// Same wording as the main view's per-pixel labels
static QString PixelValueText(int32_t value) {
    if (value == GAP_PXL_VALUE)
        return QStringLiteral("Gap");
    if (value == ERROR_PXL_VALUE)
        return QStringLiteral("Err");
    if (value == BEAM_STOP_PXL_VALUE)
        return QStringLiteral("Stop");
    if (value == SATURATED_PXL_VALUE)
        return QStringLiteral("Sat");
    return QString::number(value);
}

JFJochFollowerImage::JFJochFollowerImage(QWidget *parent) : QGraphicsView(parent) {
    setScene(new QGraphicsScene(this));
    setTransformationAnchor(QGraphicsView::AnchorViewCenter);
    setHorizontalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
    setVerticalScrollBarPolicy(Qt::ScrollBarAlwaysOff);
    setTransform(QTransform::fromScale(zoom_, zoom_));
}

void JFJochFollowerImage::SetFrame(std::shared_ptr<const QImage> frame) {
    const bool same_pointer = (frame_ == frame);
    frame_ = std::move(frame);

    if (!frame_ || frame_->isNull()) {
        scene()->clear();
        item_ = nullptr;
        return;
    }

    // The producer reuses one buffer, so normally only the pixels changed and the item stays.
    if (!item_ || !same_pointer) {
        scene()->clear();
        item_ = new JFJochImageItem(frame_);
        scene()->addItem(item_);
    }

    // The producer reassigns its buffer in place when the frame size changes, so the pointer says
    // nothing about the dimensions - compare against the size we last saw.
    if (frame_->size() != frame_size_) {
        frame_size_ = frame_->size();
        item_->refresh();
        scene()->setSceneRect(0, 0, frame_size_.width(), frame_size_.height());
        // Until the user has pointed somewhere, show the middle rather than the top-left corner
        centerOn(center_set_ ? center_ : scene()->sceneRect().center());
    }

    viewport()->update();
}

void JFJochFollowerImage::SetPixelValues(std::shared_ptr<const std::vector<int32_t>> pixels) {
    values_ = std::move(pixels);
}

void JFJochFollowerImage::CenterAt(QPointF scenePos) {
    center_ = scenePos;
    center_set_ = true;
    if (!frame_ || frame_->isNull())
        return;
    centerOn(scenePos);
}

void JFJochFollowerImage::SetZoom(double zoom, int label_font_px) {
    const QPointF center = mapToScene(viewport()->rect().center());
    zoom_ = zoom;
    label_font_px_ = label_font_px;
    setTransform(QTransform::fromScale(zoom_, zoom_));
    centerOn(center);
    emit fieldChanged(QSizeF(viewport()->width() / zoom_, viewport()->height() / zoom_));
}

void JFJochFollowerImage::wheelEvent(QWheelEvent *event) {
    // Zoom comes in fixed levels; let the wheel scroll the panel the view sits in instead
    event->ignore();
}

void JFJochFollowerImage::resizeEvent(QResizeEvent *event) {
    QGraphicsView::resizeEvent(event);
    if (center_set_)
        centerOn(center_);
    emit fieldChanged(QSizeF(viewport()->width() / zoom_, viewport()->height() / zoom_));
}

void JFJochFollowerImage::drawForeground(QPainter *painter, const QRectF &rect) {
    QGraphicsView::drawForeground(painter, rect);

    if (label_font_px_ == 0 || !values_ || !frame_ || frame_->isNull())
        return;

    const int W = frame_->width();
    const int H = frame_->height();
    const auto &pixels = *values_;
    if (static_cast<int64_t>(pixels.size()) < static_cast<int64_t>(W) * H)
        return;   // values belong to a different frame

    // Clipped to the exposed area, for the same reason as JFJochImage::drawPixelLabels.
    const QRectF visible = mapToScene(viewport()->rect()).boundingRect() & rect;
    const int x0 = std::max(0, static_cast<int>(std::floor(visible.left())));
    const int x1 = std::min(W, static_cast<int>(std::ceil(visible.right())));
    const int y0 = std::max(0, static_cast<int>(std::floor(visible.top())));
    const int y1 = std::min(H, static_cast<int>(std::ceil(visible.bottom())));
    if (x1 <= x0 || y1 <= y0 || (x1 - x0) * (y1 - y0) > kMaxLabels)
        return;

    // Lay the text out in viewport pixels so it stays a constant, readable size
    painter->save();
    painter->resetTransform();

    QFont font("DejaVu Sans Mono");
    font.setStyleHint(QFont::TypeWriter);
    font.setPixelSize(label_font_px_);
    painter->setFont(font);

    for (int y = y0; y < y1; y++) {
        for (int x = x0; x < x1; x++) {
            const QRect cell = mapFromScene(QRectF(x, y, 1, 1)).boundingRect();
            const QRgb c = frame_->pixel(x, y);
            const rgb col{.r = static_cast<uint8_t>(qRed(c)),
                          .g = static_cast<uint8_t>(qGreen(c)),
                          .b = static_cast<uint8_t>(qBlue(c))};
            painter->setPen(luminance(col) > 128.0 ? Qt::black : Qt::white);
            painter->drawText(cell, Qt::AlignCenter, PixelValueText(pixels[y * W + x]));
        }
    }

    painter->restore();
}
