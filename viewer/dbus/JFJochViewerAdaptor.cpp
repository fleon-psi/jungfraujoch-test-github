// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "JFJochViewerAdaptor.h"

void JFJochViewerAdaptor::LoadFile(const QString &filename, int image_number, int summation, const QString &token) {
    if (!token.isEmpty())
        SetHttpToken(token);
    // Forward to parent (JFJochViewerWindow)
    QMetaObject::invokeMethod(parent(), "LoadFile",
                              Q_ARG(QString, filename),
                              Q_ARG(qint64, static_cast<qint64>(image_number)),
                              Q_ARG(qint64, static_cast<qint64>(summation)),
                              Q_ARG(bool, true));
}

void JFJochViewerAdaptor::LoadFiles(const QStringList &files) {
    QMetaObject::invokeMethod(parent(), "OpenFiles", Q_ARG(QStringList, files), Q_ARG(bool, true));
}

void JFJochViewerAdaptor::LoadImage(int image_number, int summation) {
    QMetaObject::invokeMethod(parent(), "LoadImage",
                              Q_ARG(qint64, static_cast<qint64>(image_number)),
                              Q_ARG(qint64, static_cast<qint64>(summation)));
}

void JFJochViewerAdaptor::SetHttpToken(const QString &token) {
    QMetaObject::invokeMethod(parent(), "SetHttpToken", Q_ARG(QString, token));
}
