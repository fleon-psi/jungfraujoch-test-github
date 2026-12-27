// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <QColor>

// Colour used to annotate the ROI with the given enumeration index on the diffraction image.
// ROIs are enumerated boxes-then-circles-then-azimuthal, so the same running index yields the
// same colour in the image overlay (JFJochDiffractionImage::DrawROIs) and in the ROI list swatch.
inline QColor ROIAnnotationColor(int index) {
    static const QColor palette[] = {Qt::cyan, Qt::yellow, QColor(0xff, 0x57, 0x22),
                                     Qt::green, Qt::magenta, QColor(0x21, 0x96, 0xf3)};
    constexpr int n = sizeof(palette) / sizeof(palette[0]);
    return palette[((index % n) + n) % n];
}
