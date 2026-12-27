// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <optional>
#include <utility>

#include <QtCharts/QChartView>
#include <QtCharts/QValueAxis>
#include <QtCharts/QLineSeries>

class JFJochSimpleChartView  : public QChartView {
    Q_OBJECT
    bool one_over_d = false;
signals:
    void writeStatusBar(QString string, int timeout_ms = 0);

protected:
    QLineSeries *m_series = nullptr;
    QGraphicsLineItem *m_hoverLine = nullptr;
    void contextMenuEvent(QContextMenuEvent *event) override;
    void mouseMoveEvent(QMouseEvent *event) override;
    void leaveEvent(QEvent *event) override;
    std::vector<float> x, y;
    virtual QString getText(size_t idx);

public:
    JFJochSimpleChartView(QWidget *parent = nullptr);
    // y_range fixes the value range of the Y axis instead of taking it from the data - the tick
    // labels are built from it, so a caller must not change the range afterwards.
    virtual void UpdateData(const std::vector<float> &in_x, const std::vector<float> &in_y,
                            QString legend_x, QString legend_y, bool one_over_d,
                            std::optional<std::pair<double, double>> y_range = std::nullopt);
    void ClearData();
};



