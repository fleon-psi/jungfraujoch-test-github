// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "JFJochMessages.h"

class FileWriterSettings {
    FileWriterFormat hdf5_master_format_version = FileWriterFormat::NXmxVDS;
    bool overwrite_files = false;
public:
    FileWriterSettings &OverwriteExistingFiles(bool input);
    FileWriterSettings &FileFormat(FileWriterFormat input);

    FileWriterFormat GetFileFormat() const;
    bool IsOverwriteExistingFiles() const;
};
