// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <QtCharts/QChartView>
#include <QtCharts/QValueAxis>
#include <QtCharts/QLineSeries>
#include <QtCharts/QScatterSeries>
#include <QMouseEvent>
#include <QGraphicsLineItem>
#include <QGraphicsSimpleTextItem>
#include <QGraphicsRectItem>
#include <QTimer>
#include <QPointer>
#include <QColor>

#include "../../common/GoniometerAxis.h"
#include "../../reader/JFJochReaderDataset.h"

class JFJochDatasetInfoChartView : public QChartView {
    Q_OBJECT

    QPointer<QLineSeries> series = nullptr;
    QPointer<QScatterSeries> currentSeries = nullptr;
    QGraphicsLineItem *m_hoverLine = nullptr;         // vertical crosshair, at the hovered x
    QGraphicsLineItem *m_hoverLineHorizontal = nullptr;   // horizontal crosshair, at the hovered y
    QTimer *m_hoverLoadTimer = nullptr;
    int64_t m_hoverPendingIdx = -1;

    std::vector<float> values;
    QString primaryName_;                 // legend name of the active (primary) run
    int64_t binning = 1;
    int64_t curr_image = 0;

    bool m_minYZeroEnabled = true;
    bool m_yOneOverD = false;
    bool m_xUseGoniometerAxis = true;
    // Compact mode: this view is one of two stacked half-height plots. The y axis is reduced to
    // its two range ends, named by a short bold coloured label; the upper plot hides its x labels
    // (the lower one carries them for both).
    QString compact_label_;
    bool compact_hide_x_ = false;
    int compact_y_label_px_ = 0;   // width of this plot's own widest y label
    int compact_y_pad_px_ = 0;     // y label width to pad out to (0 = no padding)
    int compact_min_h_ = 0;        // height this plot needs for its own y-axis title
    int compact_title_w_ = 0;      // width of that title, reserved in the left margin
    // The y-axis name, painted upright (one letter per line) in place of Qt's rotated axis title.
    QGraphicsSimpleTextItem *compact_title_ = nullptr;
    // The other plot of a stacked pair. Both are padded out to the wider of the two y labels, so
    // both curves start at the same x.
    QPointer<JFJochDatasetInfoChartView> compact_peer_;

    void applyCompactMargins();
    void pairCompactYLabels();
    void updateCompactTitle(const QFont &title_font);
    void placeCompactTitle();

    // Place the horizontal crosshair at y (scene coords), snapping to snap_to_y when the cursor is
    // already within a few pixels of the curve. A non-finite snap_to_y never snaps.
    void setHoverLineY(double y, double snap_to_y);

    // Images the merge rejected or down-weighted (the run's frame disposition), as runs of consecutive
    // images in x, shaded behind the curve.
    struct DispositionBand { double first; double last; bool rejected; };
    std::vector<DispositionBand> bands_;
    std::vector<QGraphicsRectItem *> band_items_;
    void fillBands(const JFJochReaderDataset *dataset);
    void placeBands();
    QString bandText(int64_t image) const;

    // An image range picked by dragging over the plot, for processing; -1 = none. The drag anchor is
    // where the left button went down (NaN = no drag), so a press-and-release in place stays a click.
    int64_t sel_first_ = -1;
    int64_t sel_last_ = -1;
    double drag_anchor_x_ = NAN;
    QPoint drag_anchor_pos_;
    bool dragging_ = false;
    QGraphicsRectItem *selection_item_ = nullptr;
    int64_t imageAt(const QPoint &pos) const;   // clamped to the dataset; -1 off the plot
    void selectImageAt(const QPoint &pos);       // a click: the image (or bin) under it
    void placeSelection();

    std::optional<GoniometerAxis> goniometer_axis;
    std::optional<double> image_time_s;

    void updateChart();

    // Build regular (index or goniometer) chart
    void buildTimeDomainChart();

public:
    // One overlay line (a non-active run), drawn alongside the primary series with a legend entry.
    // x maps each value to an image number on the shared x-axis (empty => 0,1,2,... by index).
    struct NamedSeries { QString name; std::vector<float> values; QColor color; std::vector<float> x; };
private:
    std::vector<NamedSeries> overlays_;
    QColor primary_color_;                // colour of the active (primary) run, if assigned
    std::vector<float> primary_x_;        // x (image numbers) for the primary series; empty => index
    int64_t full_range_ = 0;              // total images in the dataset; fixes the x-axis to [0, n)
    // Append (binned) finite points of vals to s at x positions (xs empty => index), extending [mn,mx].
    void appendSeries(QLineSeries *s, const std::vector<float> &vals, const std::vector<float> &xs,
                      double &mn, double &mx) const;

    // FFT view toggle
    bool m_showFFT = false;

    // Cached FFT data for hover/status bar etc.
    void buildFFTChart();
    std::vector<double> m_fftMagnitudes;
    std::vector<double> m_fftFrequenciesHz;

signals:
    void imageSelected(int64_t number);
    // A range of images [first, last] picked on the plot (-1, -1 = cleared), and a request to process it.
    void rangeSelected(int64_t first, int64_t last);
    void processRangeRequested();
    void writeStatusBar(QString string, int timeout_ms = 0);

private slots:
    void onHoverLoadTimeout();
    void setBinning(int64_t val);

private:
    void changeEvent(QEvent *event) override;
    void mousePressEvent(QMouseEvent *event) override;
    void mouseMoveEvent(QMouseEvent *event) override;
    void mouseReleaseEvent(QMouseEvent *event) override;
    void leaveEvent(QEvent *event) override;
    void contextMenuEvent(QContextMenuEvent *event) override;

public:
    explicit JFJochDatasetInfoChartView(QWidget *parent = nullptr);
    void setImage(int64_t val);
    // An empty label switches compact mode off. Takes effect on the next loadValues().
    void SetCompact(const QString &axis_label, bool hide_x_labels);

    // The other plot of a stacked pair; set once on both, it keeps their y labels the same width.
    void SetCompactPeer(JFJochDatasetInfoChartView *peer) { compact_peer_ = peer; }

    // Whether the y axis starts at zero. On by default: a spot count is read against zero, while a
    // background level is not, and a plot of it this short needs the whole height for its shape.
    void SetMinYZero(bool val) { m_minYZeroEnabled = val; }

public slots:
    void resetZoom();
    // Shows a range picked here or on another plot; -1, -1 clears it.
    void setSelectedRange(int64_t first, int64_t last);

public:
    // Load the primary (active) run's values plus any overlay runs. one_over_d2 applies the same
    // d -> 1/d^2 transform to every series; primaryName/overlay names drive the legend.
    void loadValues(const std::vector<float> &input,
        int64_t image,
        bool one_over_d2,
        const JFJochReaderDataset *dataset = nullptr,
        const QString &primaryName = QString(),
        std::vector<NamedSeries> overlays = {},
        const QColor &primaryColor = QColor(),
        std::vector<float> primaryX = {},
        int64_t fullRange = 0);
};



