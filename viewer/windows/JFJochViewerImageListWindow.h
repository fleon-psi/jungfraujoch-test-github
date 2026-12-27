// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <QMainWindow>
#include <QTableView>
#include <QStandardItemModel>
#include <QSortFilterProxyModel>
#include <QMap>
#include <QSet>

#include "JFJochHelperWindow.h"
#include "../../reader/JFJochReader.h"

// The rows whose text in each filtered column is one of the values let through there, as a spreadsheet's
// column filter; a column with no entry is not filtered.
class ImageListFilterModel : public QSortFilterProxyModel {
    QMap<int, QSet<QString>> allowed;
public:
    using QSortFilterProxyModel::QSortFilterProxyModel;
    void SetFilter(int column, const QSet<QString> &values);
    void ClearFilter(int column);
    bool IsFiltered(int column) const { return allowed.contains(column); }
    bool Allows(int column, const QString &value) const;
protected:
    bool filterAcceptsRow(int source_row, const QModelIndex &source_parent) const override;
};

class JFJochViewerImageListWindow : public JFJochHelperWindow {
    Q_OBJECT

    QTableView *tableView;
    QStandardItemModel *tableModel;
    ImageListFilterModel *proxyModel;

    void setupTableModel();

    void addDataRow(int imageNumber, double backgroundEstimate,
                    const QString &indexingResult, const QString &mergeResult, int spotCount,
                    double resolutionEstimate, int64_t max_value,
                    double image_scale_factor,
                    double image_scale_cc_percent);

    void clearAllData();
    void fillTable();
    void setRowBackground(int row, const QBrush &brush);

    // Filling the table is one row per image, so it is skipped while the window is closed: the
    // dataset is kept here and showEvent() fills it. highlighted_row is the row currently marked
    // as the loaded image, so only it and its successor need repainting per frame.
    std::shared_ptr<const JFJochReaderDataset> dataset;
    bool pending_fill = false;
    int highlighted_row = -1;

public:
    explicit JFJochViewerImageListWindow(QWidget *parent = nullptr);

protected:
    void showEvent(QShowEvent *event) override;

signals:
    void imageSelected(int64_t image_number, int64_t summation);

public slots:
    void datasetLoaded(std::shared_ptr<const JFJochReaderDataset> dataset) override;
    void imageLoaded(std::shared_ptr<const JFJochReaderImage> image) override;
private slots:
    void onTableRowDoubleClicked(const QModelIndex &index);
    void onHeaderMenu(const QPoint &pos);
};




