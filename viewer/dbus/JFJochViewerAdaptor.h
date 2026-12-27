// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <QtDBus/QtDBus>
#include <QObject>
#include <QString>
#include <QDebug>

class JFJochViewerAdaptor : public QDBusAbstractAdaptor {
Q_OBJECT
    Q_CLASSINFO("D-Bus Interface", "ch.psi.jfjoch_viewer")

public:
    JFJochViewerAdaptor(QObject *parent) : QDBusAbstractAdaptor(parent) {};

public slots:
    // token: the bearer token of a protected broker dataset (ignored when empty).
    void LoadFile(const QString &filename, int image_number = 0, int summation = 1, const QString &token = QString());
    // The files of one dataset, with or without a module geometry file (told by its contents, in any order);
    // a geometry file alone goes onto the file that is open. As File > Open.
    void LoadFiles(const QStringList &files);
    void LoadImage(int image_number, int summation = 1);
    // Set the dataset token without (re)loading; the next request carries it.
    void SetHttpToken(const QString &token);
};
