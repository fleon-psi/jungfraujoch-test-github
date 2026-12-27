// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute
// SPDX-License-Identifier: GPL-3.0-only


#pragma once

#include "JFJochHelperWindow.h"
#include <QTableView>
#include <QStandardItemModel>
#include <QSortFilterProxyModel>
#include <QCloseEvent>

#include "../../common/Reflection.h"
#include "../../reader/JFJochReaderImage.h"

class JFJochViewerReflectionListWindow : public JFJochHelperWindow {
    Q_OBJECT

    std::shared_ptr<const JFJochReaderImage> image;

    void setupTableModel();
    void addReflectionRow(int index, const Reflection& r);

    QTableView* tableView = nullptr;
    QStandardItemModel* tableModel = nullptr;
    QSortFilterProxyModel* proxyModel = nullptr;

public:
    explicit JFJochViewerReflectionListWindow(QWidget* parent = nullptr);

private slots:
    void onTableRowDoubleClicked(const QModelIndex& index);

public slots:
    void datasetLoaded(std::shared_ptr<const JFJochReaderDataset> dataset) override;
    void imageLoaded(std::shared_ptr<const JFJochReaderImage> image) override;
};


