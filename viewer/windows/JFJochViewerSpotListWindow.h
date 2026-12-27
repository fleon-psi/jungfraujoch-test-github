// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "JFJochHelperWindow.h"
#include <QTableView>
#include <QSortFilterProxyModel>
#include <QStandardItemModel>
#include <QCloseEvent>
#include <vector>

#include "../../reader/JFJochReaderImage.h"
#include "../../common/JFJochMessages.h"

class JFJochViewerSpotListWindow : public JFJochHelperWindow {
    Q_OBJECT

    std::shared_ptr<const JFJochReaderImage> image;

    void setupTableModel();
    void addSpotRow(int index, const SpotToSave& s);

    QTableView* tableView = nullptr;
    QStandardItemModel* tableModel = nullptr;
    QSortFilterProxyModel* proxyModel = nullptr;

public:
    explicit JFJochViewerSpotListWindow(QWidget* parent = nullptr);

private slots:
    void onTableRowDoubleClicked(const QModelIndex& index);

public slots:
    void datasetLoaded(std::shared_ptr<const JFJochReaderDataset> dataset) override;
    void imageLoaded(std::shared_ptr<const JFJochReaderImage> image) override;
};



