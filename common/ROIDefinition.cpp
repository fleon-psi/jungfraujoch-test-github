// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

// Copyright (2019-2024) Paul Scherrer Institute

#include "ROIDefinition.h"

#include <set>
#include "JFJochException.h"

void ROIDefinition::CheckNames() const {
    std::set<std::string> names;
    const auto check = [&names](const auto &rois) {
        for (const auto &roi : rois) {
            const std::string name = roi.GetName();
            if (name.empty() || name.find('/') != std::string::npos)
                throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                                      "ROI name '" + name + "' is empty or contains a slash");
            if (!names.insert(name).second)
                throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                                      "ROI name '" + name + "' is used more than once");
        }
    };
    check(boxes);
    check(circles);
    check(azimuthal);
}
