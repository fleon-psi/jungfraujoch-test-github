// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#pragma once

#include <string>
#include <vector>

// What a file given to rugnux as a positional argument holds, read from its contents, never its name, so that
// `rugnux <images> <model> <reflections> <restraints>` works in any order without --model or -z:
//   Reflections  MTZ (the "MTZ " magic), or an mmCIF with a _refln or _diffrn_refln loop (a PDB -sf.cif)
//   Model        PDB (a file starting with a PDB record, with an ATOM or HETATM record), or an mmCIF with an
//                _atom_site loop
//   Restraints   an mmCIF with a _chem_comp_atom, _chem_link or _chem_mod loop and no atoms nor reflections: a
//                restraint dictionary (monomer library, AceDRG, grade) or a PDB Chemical Component Dictionary entry
//   Images       anything else - HDF5, CBF (an mmCIF-like file starting ###CBF, or with _array_data), and every
//                other format the readers take, which then decide. A file whose first line is neither "data_"
//                nor a PDB record is decided on that line, so an image file is not read through.
// An mmCIF holding both atoms and reflections is Ambiguous: it has to be given with --model or -z. Gzipped files
// are read through.
enum class RugnuxInputKind { Images, Model, Reflections, Restraints, Ambiguous };

const char *RugnuxInputKindName(RugnuxInputKind kind);

// Classifies a file (reads it, gunzipping where it is gzipped)
RugnuxInputKind ClassifyRugnuxInput(const std::string &path);

// The rule itself, on decompressed content: `head` is the first 16 bytes, `lines` the lines from the start.
RugnuxInputKind ClassifyRugnuxInputContent(const std::string &head, const std::vector<std::string> &lines);

// The positional inputs of a rugnux command line, split by what they hold
struct RugnuxPositionalInputs {
    std::vector<std::string> images;
    std::string model;          // empty: none
    std::string reflections;    // empty: none
    std::vector<std::string> restraints;
};

// Throws std::runtime_error (with a message for the user) on two models, two reflection files or an ambiguous file.
RugnuxPositionalInputs SplitRugnuxInputs(const std::vector<std::string> &paths);
