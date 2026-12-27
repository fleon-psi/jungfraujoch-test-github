// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "TitleLabel.h"
#include "../ViewerTheme.h"

TitleLabel::TitleLabel(QString text, QWidget *parent) : QLabel(parent) {
    // Slim section header: navy bold text with a coral accent rule, in place of a heavy 50px
    // full-width salmon bar. Keeps the salmon identity (the rule) while letting panels breathe.
    setText(text);
    QFont f = font();
    f.setBold(true);
    setFont(f);
    SetThemedStyleSheet(this, [] {
        return QString("QLabel {"
                       " color: %1;"
                       " background-color: transparent;"
                       " border-left: 3px solid #FA7268;"
                       " border-bottom: 1px solid #FA7268;"
                       " padding: 3px 6px 3px 8px; }").arg(AccentTextColor().name());
    });
    setAlignment(Qt::AlignLeft | Qt::AlignVCenter);
    setFixedHeight(26);
}
