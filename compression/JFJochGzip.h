// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <cstddef>
#include <cstdint>
#include <string>

// `text` as one gzip stream (RFC 1952)
std::string Gzip(const std::string &text);

// The bytes of a gzip stream inflated, every member of it. Throws std::runtime_error where the stream is damaged
// or cut short.
std::string Gunzip(const uint8_t *data, size_t size);
