// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <algorithm>
#include <string>
#include "JFJochException.h"

inline void CheckPath(const std::string &s) {
    // CheckPath looks validates that s can be a valid file name
    // (in practice with an added suffix, .e.g. _master.h5 or .tiff)
    // It avoids paths going outside of a given directory

    if (s.find('\0') != std::string::npos)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              "Path cannot contain a zero byte");

    // A file system takes 255 bytes for one name, suffix included
    constexpr size_t MAX_NAME_LENGTH = 200;
    for (size_t start = 0, end; start < s.size(); start = end + 1) {
        end = std::min(s.find('/', start), s.size());
        if (end - start > MAX_NAME_LENGTH)
            throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                                  "File name cannot be longer than 200 characters");
    }
    if (!s.empty() && (s.front() == '/' || s.back() == '/'))
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              "Path cannot start with slash");
    if (s.size() >= 3 && s.substr(0,3) == "../")
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              "Path cannot start with ../");
    if (s.find("/../") != std::string::npos)
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              "Path cannot contain /../");
}
