// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "RugnuxInputKind.h"

#include <algorithm>
#include <cerrno>
#include <cstring>
#include <filesystem>
#include <optional>
#include <stdexcept>

#include <zlib.h>

const char *RugnuxInputKindName(RugnuxInputKind kind) {
    switch (kind) {
        case RugnuxInputKind::Images: return "images";
        case RugnuxInputKind::Model: return "model";
        case RugnuxInputKind::Reflections: return "reflections";
        case RugnuxInputKind::Restraints: return "restraints";
        case RugnuxInputKind::Ambiguous: return "ambiguous";
    }
    return "?";
}

namespace {
    // The records a PDB file can start with (its first line that is not blank): every record type of the format
    // that precedes the coordinates. A file written by a program starts with whatever that program has to say -
    // a refined model with no title section starts with its HELIX or LINK records.
    constexpr const char *PDB_RECORDS[] = {"HEADER", "OBSLTE", "TITLE ", "SPLIT ", "CAVEAT", "COMPND", "SOURCE",
                                           "KEYWDS", "EXPDTA", "NUMMDL", "MDLTYP", "AUTHOR", "REVDAT", "SPRSDE",
                                           "JRNL  ", "REMARK", "DBREF ", "DBREF1", "DBREF2", "SEQADV", "SEQRES",
                                           "MODRES", "HET   ", "HETNAM", "HETSYN", "FORMUL", "HELIX ", "SHEET ",
                                           "SSBOND", "LINK  ", "LINKR ", "CISPEP", "SITE  ", "CRYST1", "ORIGX1",
                                           "SCALE1", "MTRIX1", "MODEL ", "ATOM  ", "HETATM"};

    // The rule, fed one line at a time; done() once the answer cannot change.
    class Sniffer {
        enum class Text { Unknown, Cif, Pdb } text = Text::Unknown;
        bool atoms = false, reflections = false, restraints = false;
        std::optional<RugnuxInputKind> decided;
    public:
        explicit Sniffer(const std::string &head) {
            if (head.starts_with("MTZ "))
                decided = RugnuxInputKind::Reflections;
            else if (head.starts_with("\x89HDF\r\n\x1a\n") || head.starts_with("###CBF")
                     || head.find('\0') != std::string::npos)
                decided = RugnuxInputKind::Images;
        }
        bool done() const { return decided.has_value(); }
        void line(const std::string &l) {
            if (decided)
                return;
            if (text == Text::Unknown) {
                const size_t i = l.find_first_not_of(" \t\r");
                if (i == std::string::npos || l[i] == '#')
                    return;
                if (l.compare(i, 5, "data_") == 0)
                    text = Text::Cif;
                else if (std::any_of(std::begin(PDB_RECORDS), std::end(PDB_RECORDS),
                                     [&](const char *r) { return l.starts_with(r); }))
                    text = Text::Pdb;
                else
                    decided = RugnuxInputKind::Images;   // not a model nor reflections: for the image readers
            }
            if (text == Text::Pdb && (l.starts_with("ATOM  ") || l.starts_with("HETATM")))
                decided = RugnuxInputKind::Model;
            if (text == Text::Cif) {
                if (l.starts_with("_array_data"))
                    decided = RugnuxInputKind::Images;   // a CBF without its ###CBF line
                atoms = atoms || l.starts_with("_atom_site.");
                reflections = reflections || l.starts_with("_refln.") || l.starts_with("_diffrn_refln.");
                restraints = restraints || l.starts_with("_chem_comp_atom.") || l.starts_with("_chem_link")
                             || l.starts_with("_chem_mod");
            }
        }
        RugnuxInputKind kind() const {
            if (decided)
                return *decided;
            if (atoms && reflections)
                return RugnuxInputKind::Ambiguous;
            if (atoms)
                return RugnuxInputKind::Model;
            if (reflections)
                return RugnuxInputKind::Reflections;
            if (restraints)
                return RugnuxInputKind::Restraints;
            return RugnuxInputKind::Images;
        }
    };

    // A text line is shorter than this
    constexpr int MAX_LINE = 4096;
    constexpr int HEAD = 16;
}

RugnuxInputKind ClassifyRugnuxInputContent(const std::string &head, const std::vector<std::string> &lines) {
    Sniffer s(head);
    for (const auto &l : lines)
        s.line(l);
    return s.kind();
}

RugnuxInputKind ClassifyRugnuxInput(const std::string &path) {
    gzFile f = gzopen(path.c_str(), "rb");
    if (f == nullptr)
        throw std::runtime_error("cannot open " + path + ": " + std::strerror(errno));
    std::string head(HEAD, '\0');
    head.resize(std::max(gzread(f, head.data(), HEAD), 0));
    Sniffer s(head);
    gzrewind(f);
    std::string buf(MAX_LINE, '\0');
    while (!s.done() && gzgets(f, buf.data(), MAX_LINE) != nullptr) {
        std::string l(buf.c_str());
        if (!l.empty() && l.back() == '\n')
            l.pop_back();
        s.line(l);
    }
    gzclose(f);
    return s.kind();
}

RugnuxPositionalInputs SplitRugnuxInputs(const std::vector<std::string> &paths) {
    RugnuxPositionalInputs out;
    for (const std::string &p : paths) {
        // what is not a file (a missing path) is left to the image readers to report
        const RugnuxInputKind kind = std::filesystem::is_regular_file(p) ? ClassifyRugnuxInput(p)
                                                                        : RugnuxInputKind::Images;
        switch (kind) {
            case RugnuxInputKind::Images:
                out.images.push_back(p);
                break;
            case RugnuxInputKind::Model:
                if (!out.model.empty())
                    throw std::runtime_error("two atomic models given, " + out.model + " and " + p + "; give one");
                out.model = p;
                break;
            case RugnuxInputKind::Reflections:
                if (!out.reflections.empty())
                    throw std::runtime_error("two reflection files given, " + out.reflections + " and " + p
                                             + "; give one");
                out.reflections = p;
                break;
            case RugnuxInputKind::Restraints:
                out.restraints.push_back(p);
                break;
            case RugnuxInputKind::Ambiguous:
                throw std::runtime_error(p + " holds both atomic coordinates (_atom_site) and reflections (_refln); "
                                         "give it with --model or -z");
        }
    }
    return out;
}
