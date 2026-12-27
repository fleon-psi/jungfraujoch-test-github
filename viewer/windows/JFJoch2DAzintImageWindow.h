// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <QComboBox>

#include "../widgets/SliderPlusBox.h"
#include "JFJochHelperWindow.h"
#include "../image_viewer/JFJochAzIntImage.h"

class JFJoch2DAzintImageWindow : public JFJochHelperWindow {
    Q_OBJECT

    SliderPlusBox *foreground_slider;
    SliderPlusBox *background_slider;

    QStatusBar *statusBar;

    JFJochAzIntImage *viewer = nullptr;

public:
    JFJoch2DAzintImageWindow(QWidget *parent = nullptr);

private slots:
    void viewerZoomOnBin(QPointF);
signals:
    void zoomOnBin(QPointF point);
public slots:
    void imageLoaded(std::shared_ptr<const JFJochReaderImage> in_dataset) override;
    void setColorMap(int color_map);
};
