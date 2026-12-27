// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "JFJochHelperWindow.h"
#include <QCloseEvent>

void JFJochHelperWindow::closeEvent(QCloseEvent *event) {
    event->accept();
    emit closing();
}

void JFJochHelperWindow::open() {
    show();
    raise();
    activateWindow();
}

void JFJochHelperWindow::toggle(bool checked) {
    if (checked)
        open();
    else
        close();
}

JFJochHelperWindow::JFJochHelperWindow(QWidget *parent) : QMainWindow(parent) {}

void JFJochHelperWindow::datasetLoaded(std::shared_ptr<const JFJochReaderDataset> in_dataset) {}

void JFJochHelperWindow::imageLoaded(std::shared_ptr<const JFJochReaderImage> image) {}
