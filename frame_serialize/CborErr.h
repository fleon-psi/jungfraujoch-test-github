// SPDX-FileCopyrightText: 2024 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include "tinycbor/cbor.h"
#include "../common/JFJochException.h"

inline void cborErr(CborError err) {
    if (err != CborNoError)
        throw JFJochException(JFJochExceptionCategory::CBORError, cbor_error_string(err));
}
