// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "RefinementRestraints.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <set>
#include <tuple>
#include <unordered_map>

#include "gemmi/neighbor.hpp"
#include "gemmi/polyheur.hpp"   // setup_entities
#include "gemmi/riding_h.hpp"   // place_hydrogens_on_all_atoms
#include "gemmi/topo.hpp"

#include "../../common/ParallelFor.h"
#include "MonomerLibrary.h"
#include "RefinementMath.h"
#include "RefinementXray.h"   // RefinementStage

using refine_math::V3;

namespace {

constexpr float CHIRAL_SIGMA = 0.2f;                  // A^3; following Evans (2007) Acta Cryst. D63, 58-61
constexpr float REPULSION_SIGMA = 0.2f;               // A
constexpr float HBOND_CONTACT = 2.6f;                 // A
constexpr float METAL_CONTACT = 1.9f;                 // A, to N, O or S
const char *const OUTER_SPHERE_RECORD = "outer-sphere";
// B similarity (BSimilarityTerm's kappa: sigma = kappa sqrt(B_i B_j)): main chain and the rest, for bonded pairs and
// pairs bonded to a common atom - REFMAC's logs list sigma near 0.1 B for main-chain bonded pairs from B 11 to 140
// A^2, the ratios between the classes are those of the fixed sigmas this replaced (1.5, 2.0, 3.0, 4.5 A^2, i.e. these
// at B = 15) - and atoms in contact, waters among them, that no bond or angle relates.
constexpr float B_KAPPA_MAIN_BOND = 0.1f, B_KAPPA_MAIN_ANGLE = 0.133f;
constexpr float B_KAPPA_SIDE_BOND = 0.2f, B_KAPPA_SIDE_ANGLE = 0.3f;
constexpr float B_KAPPA_CONTACT = 0.5f;
constexpr double B_CONTACT_DISTANCE = 4.0;           // A

bool IsMainChain(const gemmi::Atom &a) {
    static const std::set<std::string> names = {"N", "CA", "C", "O", "OXT", "P", "OP1", "OP2", "O5'", "C5'",
                                                "C4'", "C3'", "O3'"};
    return names.count(a.name) > 0;
}

bool IsMetal(const gemmi::Element &el) {
    return el.is_metal();
}

// The radius van der Waals contacts are made of, without hydrogens: the dictionary's for the atom's
// energy type, or an element's typical value where the residue is not described.
float VdwRadius(const gemmi::MonLib &monlib, const std::string &resname, const gemmi::Atom &a) {
    auto cc = monlib.monomers.find(resname);
    if (cc != monlib.monomers.end()) {
        auto it = cc->second.find_atom(a.name);
        if (it != cc->second.atoms.end()) {
            auto e = monlib.ener_lib.atoms.find(it->chem_type);
            if (e != monlib.ener_lib.atoms.end() && std::isfinite(e->second.vdw_radius))
                return static_cast<float>(e->second.vdw_radius);
        }
    }
    switch (a.element.elem) {
        case gemmi::El::C: return 1.70f;
        case gemmi::El::N: return 1.55f;
        case gemmi::El::O: return 1.52f;
        case gemmi::El::S: return 1.80f;
        case gemmi::El::P: return 1.80f;
        default: return 1.70f;
    }
}

bool CanHydrogenBond(const gemmi::MonLib &monlib, const std::string &resname, const gemmi::Atom &a) {
    if (a.element != gemmi::El::N && a.element != gemmi::El::O)
        return false;
    auto cc = monlib.monomers.find(resname);
    if (cc != monlib.monomers.end()) {
        auto it = cc->second.find_atom(a.name);
        if (it != cc->second.atoms.end()) {
            auto e = monlib.ener_lib.atoms.find(it->chem_type);
            if (e != monlib.ener_lib.atoms.end())
                return e->second.hb_type == 'D' || e->second.hb_type == 'A' || e->second.hb_type == 'B' ||
                       e->second.hb_type == 'H';
        }
    }
    return true;   // N or O of an undescribed residue
}

V3<double> At(const std::vector<std::array<double, 4>> &xyzb, int i) {
    return {xyzb[i][0], xyzb[i][1], xyzb[i][2]};
}

V3<double> Image(const RestraintRecord &r, V3<double> p) {
    return {r.rot[0] * p.x + r.rot[1] * p.y + r.rot[2] * p.z + r.tran[0],
            r.rot[3] * p.x + r.rot[4] * p.y + r.rot[5] * p.z + r.tran[1],
            r.rot[6] * p.x + r.rot[7] * p.y + r.rot[8] * p.z + r.tran[2]};
}

// The gradient at an image back on the atom it is an image of: rot^T g.
V3<double> FromImage(const RestraintRecord &r, V3<double> g) {
    return {r.rot[0] * g.x + r.rot[3] * g.y + r.rot[6] * g.z,
            r.rot[1] * g.x + r.rot[4] * g.y + r.rot[7] * g.z,
            r.rot[2] * g.x + r.rot[5] * g.y + r.rot[8] * g.z};
}

// The bonds the dictionary gives a metal atom within its own residue: none for an ion, four for a heme's iron.
int DictionaryMetalBonds(const gemmi::MonLib &monlib, const gemmi::CRA &metal) {
    auto cc = monlib.monomers.find(metal.residue->name);
    if (cc == monlib.monomers.end())
        return 0;
    int n = 0;
    for (const gemmi::Restraints::Bond &b : cc->second.rt.bonds)
        n += b.id1.atom == metal.atom->name || b.id2.atom == metal.atom->name;
    return n;
}

bool IsMetalDonor(const gemmi::Element &el) {
    return el == gemmi::El::O || el == gemmi::El::N || el == gemmi::El::S;
}

// The modification a donor's residue takes when it binds a metal: the proton the bond replaces, as the
// library's own ZN-HISND, ZN-HISNE and ZN-CYS links have it.
std::string MetalDonorModification(const std::string &resname, const std::string &atom) {
    if (resname == "HIS" && atom == "ND1")
        return "DEL-HD1";
    if (resname == "HIS" && atom == "NE2")
        return "DEL-HE2";
    if (resname == "CYS" && atom == "SG")
        return "CYSmod1";
    return "";
}

// The model's LINK / struct_conn records between a metal atom (an ion, or the iron of a heme) and an O, N or S
// that no link of the dictionary describes (its ZN-CYS, ZN-HISND, ZN-HISNE, FE-CYS, FE-HISND and FE-HISNE are
// taken as they are): a link of one bond is made for each in `monlib`, at the distance of the library's statistics
// of metal sites (EmbeddedMetalDistance) for the two elements and the site's coordination - the number of records
// between the metal and an O, N or S, plus the bonds its own residue's dictionary gives it (a heme's four pyrrole
// N) - and the record is pointed at it, so that prepare_topology() restrains it like any other link.
// Only the bond: no angles at the metal. Sites are taken from the records, as REFMAC takes links from the
// coordinate file, but only where the model makes the contact an inner-sphere one: no further than the
// library's distance plus INNER_SHELL_MARGIN. A record at an outer-sphere distance (a Mg "bonded" to an O at
// 2.9 A) would otherwise pull the ion onto that O; it stays a contact (BuildRepulsions, METAL_CONTACT), and the
// coordination counts only the records taken.
// Records to a symmetry mate are left out, as every bond to a symmetry mate is (BuildRefinementTopology).
// Returns the number of links made; `refused` the records left as contacts for their distance.
// Distances as surveyed by Harding (2001) Acta Cryst. D57, 401-411 and (2006) Acta Cryst. D62, 678-682,
// and for Mg, Na and K at nucleic acids by Leonarski, D'Ascenzo & Auffinger (2017) Nucleic Acids Res. 45, 987-1004
int AddMetalLinks(gemmi::Structure &st, gemmi::MonLib &monlib, int &refused) {
    gemmi::Model &model = st.models.at(0);
    struct Site {
        gemmi::Connection *conn;
        gemmi::CRA metal, donor;
        bool metal_first;   // the metal is partner1
        double d;           // A, in the model
    };
    std::vector<Site> records;
    std::unordered_map<const gemmi::Atom *, int> claimed;
    for (gemmi::Connection &conn : st.connections) {
        gemmi::CRA a = model.find_cra(conn.partner1, true), b = model.find_cra(conn.partner2, true);
        if (!a.atom || !b.atom)
            continue;
        const bool a_metal = IsMetal(a.atom->element), b_metal = IsMetal(b.atom->element);
        if (a_metal == b_metal)
            continue;
        const gemmi::CRA &metal = a_metal ? a : b, &donor = a_metal ? b : a;
        if (!IsMetalDonor(donor.atom->element))
            continue;
        const double d = st.cell.find_nearest_image(metal.atom->pos, donor.atom->pos, conn.asu).dist();
        records.push_back({&conn, metal, donor, a_metal, d});
        claimed[metal.atom]++;
    }
    // The records within the inner shell, judged at the coordination the records claim (the dictionary's links taken
    // as they are): the site's coordination is then every record taken, a symmetry mate's or a described one too.
    std::vector<Site> sites;
    std::unordered_map<const gemmi::Atom *, int> coordination;
    refused = 0;
    for (const Site &rec : records) {
        const gemmi::Connection &conn = *rec.conn;
        const gemmi::CRA &a = rec.metal_first ? rec.metal : rec.donor, &b = rec.metal_first ? rec.donor : rec.metal;
        // (a link name the library does not have, such as one an earlier run made, describes nothing)
        const bool described = (!conn.link_id.empty() && monlib.get_link(conn.link_id) != nullptr) ||
                               std::get<0>(monlib.match_link(*a.residue, a.atom->name, conn.partner1.altloc, *b.residue,
                                                             b.atom->name, conn.partner2.altloc)) != nullptr;
        double distance = 0, sigma = 0;
        const int claimed_n = DictionaryMetalBonds(monlib, rec.metal) + claimed[rec.metal.atom];
        if (!described &&
            EmbeddedMetalDistance(rec.metal.atom->element.elem, rec.donor.atom->element.elem, claimed_n, distance, sigma) &&
            rec.d > distance + INNER_SHELL_MARGIN) {
            // named so that prepare_topology() matches it to no link, not even the one made for another site
            // of the same residues and atoms (BuildRefinementTopology restores the record's own name after it)
            rec.conn->link_id = OUTER_SPHERE_RECORD;
            refused++;
            continue;
        }
        if (coordination.count(rec.metal.atom) == 0)
            coordination[rec.metal.atom] = DictionaryMetalBonds(monlib, rec.metal);
        coordination[rec.metal.atom]++;
        if (!described && conn.asu != gemmi::Asu::Different)
            sites.push_back(rec);
    }
    int made = 0;
    for (const Site &site : sites) {
        double distance = 0, sigma = 0;
        if (!EmbeddedMetalDistance(site.metal.atom->element.elem, site.donor.atom->element.elem,
                                   coordination[site.metal.atom], distance, sigma))
            continue;
        const gemmi::Connection &conn = *site.conn;
        gemmi::ChemLink link;
        link.side1.comp = conn.partner1.res_id.name;
        link.side2.comp = conn.partner2.res_id.name;
        (site.metal_first ? link.side2 : link.side1).mod =
            MetalDonorModification(site.donor.residue->name, site.donor.atom->name);
        link.id = "metal-" + std::to_string(made);
        link.name = link.id;
        link.rt.bonds.push_back({gemmi::Restraints::AtomId{1, conn.partner1.atom_name},
                                 gemmi::Restraints::AtomId{2, conn.partner2.atom_name},
                                 gemmi::BondType::Metal, false, distance, sigma, distance, sigma});
        monlib.links.emplace(link.id, link);
        site.conn->link_id = link.id;
        made++;
    }
    return made;
}

// A sugar bonded to its neighbour with no LINK record for it (a chitotriose built without them): a record made for
// each atom of a pyranose within SUGAR_BOND_MAX of an atom of another residue that a link of the library joins it
// to (the glycosidic links, the one to Asn, ...). Without it the bond would be restrained by nothing and repelled
// as a contact. Pairs within one asymmetric unit only. Returns the number of records made.
int AddSugarLinks(gemmi::Structure &st, const gemmi::MonLib &monlib) {
    constexpr double SUGAR_BOND_MAX = 2.0;   // A; a C-O glycosidic bond is 1.44 A
    gemmi::Model &model = st.models.at(0);
    std::set<std::pair<const gemmi::Atom *, const gemmi::Atom *>> recorded;
    for (const gemmi::Connection &conn : st.connections) {
        const gemmi::CRA a = model.find_cra(conn.partner1, true), b = model.find_cra(conn.partner2, true);
        recorded.insert({a.atom, b.atom});
        recorded.insert({b.atom, a.atom});
    }
    int made = 0;
    for (gemmi::Chain &ch1 : model.chains)
        for (gemmi::Residue &r1 : ch1.residues) {
            const auto cc = monlib.monomers.find(r1.name);
            if (cc == monlib.monomers.end() || cc->second.group != gemmi::ChemComp::Group::Pyranose)
                continue;
            for (gemmi::Atom &a1 : r1.atoms)
                for (gemmi::Chain &ch2 : model.chains)
                    for (gemmi::Residue &r2 : ch2.residues)
                        for (gemmi::Atom &a2 : r2.atoms) {
                            // two conformers (A with B) are never bonded; a blank altloc pairs with any
                            if (&r1 == &r2 || a1.is_hydrogen() || a2.is_hydrogen() || recorded.count({&a1, &a2}) ||
                                (a1.altloc && a2.altloc && a1.altloc != a2.altloc) ||
                                a1.pos.dist(a2.pos) > SUGAR_BOND_MAX ||
                                std::get<0>(monlib.match_link(r1, a1.name, a1.altloc, r2, a2.name, a2.altloc)) == nullptr)
                                continue;
                            gemmi::Connection c;
                            c.name = "sugar" + std::to_string(++made);
                            c.type = gemmi::Connection::Covale;
                            c.asu = gemmi::Asu::Same;
                            c.partner1 = gemmi::AtomAddress(ch1.name, r1.seqid, r1.name, a1.name, a1.altloc);
                            c.partner2 = gemmi::AtomAddress(ch2.name, r2.seqid, r2.name, a2.name, a2.altloc);
                            c.reported_distance = a1.pos.dist(a2.pos);
                            st.connections.push_back(c);
                            recorded.insert({&a1, &a2});
                            recorded.insert({&a2, &a1});
                        }
        }
    return made;
}

}  // namespace

void RetypeAtom(RefinementTopology &topo, const gemmi::Residue &res, const gemmi::Atom &a, int i,
                const std::vector<int> &donors) {
    const gemmi::MonLib &monlib = *topo.monlib;
    topo.element[i] = a.element.elem;
    topo.metal[i] = IsMetal(a.element);
    topo.vdw_radius[i] = VdwRadius(monlib, res.name, a);
    topo.hbond[i] = res.is_water() || CanHydrogenBond(monlib, res.name, a);
    // its bonds go, with what they excluded from the repulsions
    for (int j : topo.excluded[i])
        if (j != i)
            std::erase(topo.excluded[j], i);
    topo.excluded[i] = {i};
    auto without_i = [&](const RestraintSet &set) {
        RestraintSet out;
        for (RestraintRecord r : set.records)
            if (r.atom[0] != i && r.atom[1] != i) {
                r.slot = 0;
                out.Add(r, 2);
            }
        return out;
    };
    topo.metal_bonds = without_i(topo.metal_bonds);
    // a metal: a bond to each of its donors, at the coordination they make
    if (topo.metal[i]) {
        for (int j : donors) {
            double distance = 0, sigma = 0;
            if (!EmbeddedMetalDistance(a.element.elem, topo.element[j], static_cast<int>(donors.size()), distance, sigma))
                continue;
            RestraintRecord r;
            r.kind = static_cast<int>(RestraintKind::Bond);
            r.atom[0] = j;
            r.atom[1] = i;
            r.ideal = static_cast<float>(distance);
            r.sigma = static_cast<float>(sigma);
            topo.metal_bonds.Add(r, 2);
            topo.excluded[i].push_back(j);
            topo.excluded[j].push_back(i);
            std::sort(topo.excluded[j].begin(), topo.excluded[j].end());
        }
        std::sort(topo.excluded[i].begin(), topo.excluded[i].end());
    }
    topo.metal_bonds.Finalize(topo.element.size());
}

void DropBRestraints(RefinementTopology &topo, const std::vector<char> &drop) {
    RestraintSet adp;
    for (const RestraintRecord &r : topo.adp.records)
        if (!drop[r.atom[0]] && !drop[r.atom[1]])
            adp.Add(r, 2);
    topo.adp = adp;
    topo.adp.Finalize(topo.element.size());
}

void RestraintSet::Add(RestraintRecord r, int n_atoms_of_r) {
    r.slot = n_slots;
    n_slots += n_atoms_of_r;
    records.push_back(r);
}

void RestraintSet::Append(const RestraintSet &other, size_t nthreads) {
    const int plane_offset = static_cast<int>(plane_atoms.size());
    const size_t first = records.size();
    const int n = static_cast<int>(other.records.size());
    records.resize(first + n);
    ParallelChunks(n, ThreadsForWork(n, nthreads, 16384), [&](int lo, int hi) {
        for (int k = lo; k < hi; k++) {
            RestraintRecord r = other.records[k];
            r.slot += n_slots;
            if (r.kind == static_cast<int>(RestraintKind::Plane))
                r.atom[0] += plane_offset;
            records[first + k] = r;
        }
    });
    plane_atoms.insert(plane_atoms.end(), other.plane_atoms.begin(), other.plane_atoms.end());
    n_slots += other.n_slots;
}

void RestraintSet::Finalize(size_t n_atoms, size_t nthreads) {
    slot_atom.assign(n_slots, -1);
    // each record's own slots
    const int n_records = static_cast<int>(records.size());
    ParallelChunks(n_records, ThreadsForWork(n_records, nthreads, 16384), [&](int lo, int hi) {
        for (int i = lo; i < hi; i++) {
            const RestraintRecord &r = records[i];
            if (r.kind == static_cast<int>(RestraintKind::Plane)) {
                for (int k = 0; k < r.atom[1]; k++)
                    slot_atom[r.slot + k] = plane_atoms[r.atom[0] + k];
            } else {
                const int n = RestraintAtomCount(r);
                for (int k = 0; k < n; k++)
                    slot_atom[r.slot + k] = r.atom[k];
            }
        }
    });
    // per atom its slots in slot order: each run of atoms on a thread, which walks all the slots for its own
    const size_t runs = ThreadsForWork(n_slots, nthreads, 65536);
    auto atoms_of = [&](size_t k) { return std::pair<int, int>(n_atoms * k / runs, n_atoms * (k + 1) / runs); };
    slot_start.assign(n_atoms + 1, 0);
    ParallelFor(static_cast<int>(runs), nthreads, [&](int k) {
        const auto [lo, hi] = atoms_of(k);
        for (int a : slot_atom)
            if (a >= lo && a < hi)
                slot_start[a + 1]++;
    });
    for (size_t a = 0; a < n_atoms; a++)
        slot_start[a + 1] += slot_start[a];
    slot_index.assign(slot_start[n_atoms], 0);
    ParallelFor(static_cast<int>(runs), nthreads, [&](int k) {
        const auto [lo, hi] = atoms_of(k);
        std::vector<int> fill(slot_start.begin() + lo, slot_start.begin() + hi);
        for (int s = 0; s < n_slots; s++)
            if (const int a = slot_atom[s]; a >= lo && a < hi)
                slot_index[fill[a - lo]++] = s;
    });
}

double RestraintValue(const RestraintSet &set, const RestraintRecord &r, const std::vector<std::array<double, 4>> &xyzb) {
    V3<double> g[4];
    switch (static_cast<RestraintKind>(r.kind)) {
        case RestraintKind::Bond:
            return refine_math::Norm(At(xyzb, r.atom[0]) - At(xyzb, r.atom[1]));
        case RestraintKind::Angle: {
            const V3<double> u = At(xyzb, r.atom[0]) - At(xyzb, r.atom[1]), v = At(xyzb, r.atom[2]) - At(xyzb, r.atom[1]);
            return std::atan2(refine_math::Norm(refine_math::Cross(u, v)), refine_math::Dot(u, v)) / refine_math::DEG;
        }
        case RestraintKind::Torsion:
            return refine_math::Dihedral(At(xyzb, r.atom[0]), At(xyzb, r.atom[1]), At(xyzb, r.atom[2]),
                                         At(xyzb, r.atom[3]), g) / refine_math::DEG;
        case RestraintKind::Chiral: {
            const V3<double> c = At(xyzb, r.atom[0]);
            return refine_math::Dot(At(xyzb, r.atom[1]) - c,
                                    refine_math::Cross(At(xyzb, r.atom[2]) - c, At(xyzb, r.atom[3]) - c));
        }
        case RestraintKind::Repulsion:
            return refine_math::Norm(At(xyzb, r.atom[0]) - Image(r, At(xyzb, r.atom[1])));
        case RestraintKind::BSimilarity:
            return xyzb[r.atom[0]][3] - xyzb[r.atom[1]][3];
        case RestraintKind::NcsDistance:
            return refine_math::Norm(At(xyzb, r.atom[0]) - At(xyzb, r.atom[1])) -
                   refine_math::Norm(At(xyzb, r.atom[2]) - At(xyzb, r.atom[3]));
        case RestraintKind::Plane:
            break;
    }
    (void) set;
    return NAN;
}

namespace {
// E of a restraint of the kinds over up to four atoms (not a plane, not a B similarity), its gradient in g[0..n).
double RecordTerm(const RestraintRecord &r, const std::vector<std::array<double, 4>> &xyzb, V3<double> g[4], int &n) {
    const double ideal = r.ideal, sigma = r.sigma;
    double e = 0;
    n = 0;
    switch (static_cast<RestraintKind>(r.kind)) {
        case RestraintKind::Bond:
            e = refine_math::BondTerm(At(xyzb, r.atom[0]), At(xyzb, r.atom[1]), ideal, sigma, g);
            n = 2;
            break;
        case RestraintKind::Angle:
            e = refine_math::AngleTerm(At(xyzb, r.atom[0]), At(xyzb, r.atom[1]), At(xyzb, r.atom[2]), ideal, sigma, g);
            n = 3;
            break;
        case RestraintKind::Torsion:
            e = refine_math::TorsionTerm(At(xyzb, r.atom[0]), At(xyzb, r.atom[1]), At(xyzb, r.atom[2]),
                                         At(xyzb, r.atom[3]), ideal, sigma, r.period, g);
            n = 4;
            break;
        case RestraintKind::Chiral:
            e = refine_math::ChiralTerm(At(xyzb, r.atom[0]), At(xyzb, r.atom[1]), At(xyzb, r.atom[2]),
                                        At(xyzb, r.atom[3]), ideal, sigma, g);
            n = 4;
            break;
        case RestraintKind::NcsDistance:
            e = refine_math::NcsDistanceTerm(At(xyzb, r.atom[0]), At(xyzb, r.atom[1]), At(xyzb, r.atom[2]),
                                             At(xyzb, r.atom[3]), sigma, ideal, g);
            n = 4;
            break;
        case RestraintKind::Repulsion:
            e = refine_math::RepulsionTerm(At(xyzb, r.atom[0]), Image(r, At(xyzb, r.atom[1])), ideal, sigma, g);
            g[1] = FromImage(r, g[1]);
            n = 2;
            break;
        default:
            break;
    }
    return e;
}
}  // namespace

double EvaluateRestraints(const RestraintSet &set, const std::vector<std::array<double, 4>> &xyzb,
                          std::vector<std::array<double, 4>> *grad) {
    double sum = 0;
    std::vector<V3<double>> px, pg;
    for (const RestraintRecord &r : set.records) {
        V3<double> g[4] = {};
        int n = 0;
        double e = 0;
        const double sigma = r.sigma;
        switch (static_cast<RestraintKind>(r.kind)) {
            case RestraintKind::Plane: {
                const int m = r.atom[1];
                px.resize(m);
                pg.resize(m);
                for (int k = 0; k < m; k++)
                    px[k] = At(xyzb, set.plane_atoms[r.atom[0] + k]);
                e = refine_math::PlaneTerm(px.data(), m, sigma, pg.data());
                if (grad != nullptr)
                    for (int k = 0; k < m; k++) {
                        std::array<double, 4> &d = (*grad)[set.plane_atoms[r.atom[0] + k]];
                        d[0] += pg[k].x;
                        d[1] += pg[k].y;
                        d[2] += pg[k].z;
                    }
                break;
            }
            case RestraintKind::BSimilarity: {
                double gi = 0, gj = 0;
                e = refine_math::BSimilarityTerm(xyzb[r.atom[0]][3], xyzb[r.atom[1]][3], sigma, gi, gj);
                if (grad != nullptr) {
                    (*grad)[r.atom[0]][3] += gi;
                    (*grad)[r.atom[1]][3] += gj;
                }
                break;
            }
            default:
                e = RecordTerm(r, xyzb, g, n);
        }
        sum += e;
        if (grad != nullptr)
            for (int k = 0; k < n; k++) {
                std::array<double, 4> &d = (*grad)[r.atom[k]];
                d[0] += g[k].x;
                d[1] += g[k].y;
                d[2] += g[k].z;
            }
    }
    return sum;
}

double RestraintEnergy(const RestraintSet &set, const std::vector<std::array<double, 4>> &xyzb, size_t nthreads) {
    const int n_records = static_cast<int>(set.records.size());
    std::vector<double> e(n_records);
    ParallelChunks(n_records, ThreadsForWork(n_records, nthreads, 16384), [&](int lo, int hi) {
        std::vector<V3<double>> px, pg;
        for (int i = lo; i < hi; i++) {
            const RestraintRecord &r = set.records[i];
            const double sigma = r.sigma;
            if (r.kind == static_cast<int>(RestraintKind::Plane)) {
                const int m = r.atom[1];
                px.resize(m);
                pg.resize(m);
                for (int k = 0; k < m; k++)
                    px[k] = At(xyzb, set.plane_atoms[r.atom[0] + k]);
                e[i] = refine_math::PlaneTerm(px.data(), m, sigma, pg.data());
            } else if (r.kind == static_cast<int>(RestraintKind::BSimilarity)) {
                double gi = 0, gj = 0;
                e[i] = refine_math::BSimilarityTerm(xyzb[r.atom[0]][3], xyzb[r.atom[1]][3], sigma, gi, gj);
            } else {
                V3<double> g[4] = {};
                int n = 0;
                e[i] = RecordTerm(r, xyzb, g, n);
            }
        }
    });
    double sum = 0;
    for (double x : e)
        sum += x;
    return sum;
}

void AppendGaussNewtonRows(const RestraintSet &set, const std::vector<std::array<double, 4>> &xyzb, size_t lo,
                           size_t hi, RestraintJacobian &jac) {
    auto row = [&](int atom, double x, double y, double z, double b) {
        jac.atom.push_back(atom);
        jac.j.push_back({x, y, z, b});
    };
    std::vector<V3<double>> px, pg;
    for (size_t i_record = lo; i_record < hi; i_record++) {
        const RestraintRecord &r = set.records[i_record];
        const RestraintKind kind = static_cast<RestraintKind>(r.kind);
        if (kind == RestraintKind::Plane) {
            // each atom's distance from the plane a residual of its own, d r_i / d x_j = (delta_ij - 1/n) normal / sigma
            // (the normal held), so one row per atom of the plane over all of them
            const int m = r.atom[1];
            px.resize(m);
            pg.resize(m);
            for (int k = 0; k < m; k++)
                px[k] = At(xyzb, set.plane_atoms[r.atom[0] + k]);
            refine_math::PlaneTerm(px.data(), m, static_cast<double>(r.sigma), pg.data());
            const double c = std::sqrt(2.0) / r.sigma;
            V3<double> nv{0, 0, 0};
            for (int k = 0; k < m; k++)   // the normal from the largest of the gradients (each is 2 r_k / sigma n)
                if (refine_math::Norm(pg[k]) > refine_math::Norm(nv))
                    nv = pg[k];
            if (refine_math::Norm(nv) == 0)
                continue;
            nv = (1.0 / refine_math::Norm(nv)) * nv;
            for (int i = 0; i < m; i++) {
                for (int k = 0; k < m; k++) {
                    const double f = c * ((i == k ? 1.0 : 0.0) - 1.0 / m);
                    row(set.plane_atoms[r.atom[0] + k], f * nv.x, f * nv.y, f * nv.z, 0);
                }
                jac.start.push_back(static_cast<int>(jac.atom.size()));
            }
            continue;
        }
        // E = residual^2 (or close to it): its gradient is 2 residual grad(residual), so J = g / sqrt(2 E) gives the
        // Gauss-Newton term 2 grad(residual) grad(residual)^T = J J^T; nothing where E is 0
        if (kind == RestraintKind::BSimilarity) {
            double gi = 0, gj = 0;
            const double e = refine_math::BSimilarityTerm(xyzb[r.atom[0]][3], xyzb[r.atom[1]][3],
                                                          static_cast<double>(r.sigma), gi, gj);
            if (!(e > 0))
                continue;
            const double f = 1.0 / std::sqrt(2.0 * e);
            row(r.atom[0], 0, 0, 0, f * gi);
            row(r.atom[1], 0, 0, 0, f * gj);
        } else {
            V3<double> g[4] = {};
            int n = 0;
            const double e = RecordTerm(r, xyzb, g, n);
            if (!(e > 0))
                continue;
            const double f = 1.0 / std::sqrt(2.0 * e);
            for (int k = 0; k < n; k++)
                row(r.atom[k], f * g[k].x, f * g[k].y, f * g[k].z, 0);
        }
        jac.start.push_back(static_cast<int>(jac.atom.size()));
    }
}

namespace {
// The rows of the records lo to hi - 1 (RestraintGaussNewton).
RestraintJacobian GaussNewtonRows(const RestraintSet &set, const std::vector<std::array<double, 4>> &xyzb, size_t lo,
                                  size_t hi) {
    RestraintJacobian jac;
    jac.start.push_back(0);
    AppendGaussNewtonRows(set, xyzb, lo, hi, jac);
    return jac;
}
}  // namespace

RestraintJacobian RestraintGaussNewton(const RestraintSet &set, const std::vector<std::array<double, 4>> &xyzb,
                                       size_t nthreads) {
    // the records in runs on the threads, the runs' rows joined in order
    const size_t n = set.records.size(), runs = ThreadsForWork(n, nthreads, 4096);
    std::vector<RestraintJacobian> part(runs);
    ParallelFor(static_cast<int>(runs), nthreads, [&](int k) {
        part[k] = GaussNewtonRows(set, xyzb, n * k / runs, n * (k + 1) / runs);
    });
    if (runs == 1)
        return std::move(part[0]);
    std::vector<size_t> row(runs + 1, 0), entry(runs + 1, 0);
    for (size_t k = 0; k < runs; k++) {
        row[k + 1] = row[k] + part[k].start.size() - 1;
        entry[k + 1] = entry[k] + part[k].atom.size();
    }
    RestraintJacobian jac;
    jac.start.assign(row.back() + 1, 0);
    jac.atom.resize(entry.back());
    jac.j.resize(entry.back());
    ParallelFor(static_cast<int>(runs), nthreads, [&](int k) {
        for (size_t r = 1; r < part[k].start.size(); r++)
            jac.start[row[k] + r] = static_cast<int>(entry[k]) + part[k].start[r];
        std::copy(part[k].atom.begin(), part[k].atom.end(), jac.atom.begin() + entry[k]);
        std::copy(part[k].j.begin(), part[k].j.end(), jac.j.begin() + entry[k]);
    });
    return jac;
}

gemmi::Position SpecialPosition::OnSite(const gemmi::Position &p) const {
    gemmi::Vec3 sum = p;
    for (const gemmi::Transform &t : ops)
        sum += t.apply(p);
    return gemmi::Position(sum / static_cast<double>(multiplicity));
}

SpecialPosition SiteSymmetry(const gemmi::UnitCell &cell, const gemmi::Position &p) {
    SpecialPosition sp;
    const gemmi::Fractional f = cell.fractionalize(p);
    gemmi::Mat33 sum;   // the identity
    for (const gemmi::FTransform &im : cell.images) {
        const gemmi::Fractional g = im.apply(f);
        const gemmi::Fractional shift(std::round(f.x - g.x), std::round(f.y - g.y), std::round(f.z - g.z));
        if (cell.orthogonalize_difference(g + shift - f).length() >= SPECIAL_POSITION_TOLERANCE)
            continue;
        gemmi::Transform t;
        t.mat = cell.orth.mat.multiply(im.mat).multiply(cell.frac.mat);
        t.vec = cell.orth.mat.multiply(im.vec + shift);
        sp.ops.push_back(t);
        for (int u = 0; u < 3; u++)
            for (int v = 0; v < 3; v++)
                sum[u][v] += t.mat[u][v];
    }
    sp.multiplicity = static_cast<int>(sp.ops.size()) + 1;
    for (int u = 0; u < 3; u++)
        for (int v = 0; v < 3; v++)
            sp.projector[u][v] = sum[u][v] / sp.multiplicity;
    return sp;
}

std::vector<SpecialPosition> FindSpecialPositions(const gemmi::Structure &st) {
    std::vector<SpecialPosition> out;
    const gemmi::SpaceGroup *sg = st.find_spacegroup();
    if (sg == nullptr || st.models.empty())
        return out;
    gemmi::UnitCell cell = st.cell;
    cell.set_cell_images_from_spacegroup(sg);
    int i = 0;
    for (const gemmi::Chain &ch : st.models[0].chains)
        for (const gemmi::Residue &r : ch.residues)
            for (const gemmi::Atom &a : r.atoms) {
                SpecialPosition sp = SiteSymmetry(cell, a.pos);
                sp.atom = i++;
                if (!sp.ops.empty() && a.occ > 0)   // an atom that is not there (occupancy 0) is on no site
                    out.push_back(sp);
            }
    return out;
}

RefinementTopology BuildRefinementTopology(gemmi::Structure &st, bool hydrogens,
                                           const RestraintDictionary &dictionary) {
    RefinementTopology out;
    gemmi::Model &model = st.models.at(0);
    out.monlib = std::make_shared<gemmi::MonLib>(MonomerLibraryWith(dictionary));
    gemmi::MonLib &monlib = *out.monlib;
    gemmi::setup_entities(st);
    // The records keep the link names they were read with: the links made here live in this topology's library
    // only, and a name written out with the model would describe nothing to the next run.
    std::vector<std::string> link_ids;
    for (const gemmi::Connection &conn : st.connections)
        link_ids.push_back(conn.link_id);
    out.metal_links = AddMetalLinks(st, monlib, out.metal_links_refused);
    out.sugar_links = AddSugarLinks(st, monlib);
    gemmi::Logger quiet;   // missing atoms and unknown residues are what the fixed residues report
    quiet.threshold = 0;
    out.topo = gemmi::prepare_topology(st, monlib, 0,
                                       hydrogens ? gemmi::HydrogenChange::ReAddButWater : gemmi::HydrogenChange::NoChange,
                                       /*reorder=*/false, quiet, /*ignore_unknown_links=*/true, /*use_cispeps=*/true);
    for (size_t i = 0; i < link_ids.size(); i++)
        st.connections[i].link_id = link_ids[i];
    gemmi::Topo *topo = out.topo.get();

    // the atoms as they are now, hydrogens added
    std::unordered_map<const gemmi::Atom *, int> index;
    std::vector<const gemmi::Residue *> residue_of;
    for (const gemmi::Chain &ch : model.chains)
        for (const gemmi::Residue &r : ch.residues)
            for (const gemmi::Atom &a : r.atoms) {
                index[&a] = static_cast<int>(residue_of.size());
                residue_of.push_back(&r);
            }
    const size_t n = residue_of.size();
    // the atoms on special positions, exactly on them (hydrogens are on none: a water's are not added)
    out.special = FindSpecialPositions(st);
    out.special_index.assign(n, -1);
    {
        std::vector<gemmi::Atom *> atoms;
        for (gemmi::Chain &ch : model.chains)
            for (gemmi::Residue &r : ch.residues)
                for (gemmi::Atom &a : r.atoms)
                    atoms.push_back(&a);
        for (size_t k = 0; k < out.special.size(); k++) {
            out.special_index[out.special[k].atom] = static_cast<int>(k);
            atoms[out.special[k].atom]->pos = out.special[k].OnSite(atoms[out.special[k].atom]->pos);
        }
    }
    out.refinable.assign(n, 0);
    out.vdw_radius.assign(n, 1.7f);
    out.hbond.assign(n, 0);
    out.metal.assign(n, 0);
    out.altloc.assign(n, 0);
    out.element.assign(n, gemmi::El::X);
    out.rider_parent.assign(n, -1);
    for (const gemmi::Topo::Bond &b : topo->bonds)
        for (int k = 0; k < 2; k++)
            if (b.atoms[k]->is_hydrogen() && !b.atoms[1 - k]->is_hydrogen())
                out.rider_parent[index.at(b.atoms[k])] = index.at(b.atoms[1 - k]);
    // A hydrogen gemmi could not place, or with no parent, scatters nothing.
    for (gemmi::Chain &ch : model.chains)
        for (gemmi::Residue &r : ch.residues)
            for (gemmi::Atom &a : r.atoms)
                if (a.is_hydrogen() && (out.rider_parent[index.at(&a)] < 0 || !std::isfinite(a.pos.x))) {
                    a.occ = 0;
                    out.rider_parent[index.at(&a)] = -1;
                    if (!std::isfinite(a.pos.x))
                        a.pos = r.atoms.front().pos;
                }

    // A residue is refined where the dictionary describes it and every one of its atoms.
    std::set<std::string> fixed_names;
    for (const gemmi::Topo::ChainInfo &ci : topo->chain_infos)
        for (const gemmi::Topo::ResInfo &ri : ci.res_infos) {
            const gemmi::Residue &res = *ri.res;
            bool known = ri.orig_chemcomp != nullptr && monlib.monomers.count(res.name) > 0;
            for (const gemmi::Atom &a : res.atoms)
                known = known && ri.get_final_chemcomp(a.altloc).has_atom(a.name);
            if (known)
                out.restrained_residues++;
            else {
                out.fixed_residues++;
                fixed_names.insert(res.name);
            }
            for (const gemmi::Atom &a : res.atoms) {
                const auto it = index.find(&a);
                if (it == index.end())
                    continue;
                const int i = it->second;
                out.refinable[i] = known && a.occ > 0 && !a.is_hydrogen();
                out.vdw_radius[i] = VdwRadius(monlib, res.name, a);
                out.hbond[i] = res.is_water() || CanHydrogenBond(monlib, res.name, a);
                out.metal[i] = IsMetal(a.element);
                out.altloc[i] = a.altloc;
                out.element[i] = a.element.elem;
            }
        }
    out.fixed_names.assign(fixed_names.begin(), fixed_names.end());

    auto idx = [&](const gemmi::Atom *a) { return index.at(a); };
    auto has_h = [](std::initializer_list<const gemmi::Atom *> atoms) {
        for (const gemmi::Atom *a : atoms)
            if (a->is_hydrogen())
                return true;
        return false;
    };
    auto any_refinable = [&](std::initializer_list<int> atoms) {
        for (int a : atoms)
            if (out.refinable[a])
                return true;
        return false;
    };
    std::vector<std::set<int>> excluded(n);
    std::vector<std::vector<int>> bonded(n);
    for (size_t i = 0; i < n; i++)
        excluded[i].insert(static_cast<int>(i));

    for (const gemmi::Topo::Bond &b : topo->bonds) {
        if (b.asu == gemmi::Asu::Different || has_h({b.atoms[0], b.atoms[1]}))
            continue;
        const int i = idx(b.atoms[0]), j = idx(b.atoms[1]);
        excluded[i].insert(j);
        excluded[j].insert(i);
        bonded[i].push_back(j);
        bonded[j].push_back(i);
        if (!any_refinable({i, j}) || !(b.restr->esd > 0))
            continue;
        RestraintRecord r;
        r.kind = static_cast<int>(RestraintKind::Bond);
        r.atom[0] = i;
        r.atom[1] = j;
        r.ideal = static_cast<float>(b.restr->value);
        r.sigma = static_cast<float>(b.restr->esd);
        if (out.metal[i] || out.metal[j])
            out.metal_bonds.Add(r, 2);   // a metal's coordination, kept apart from the covalent bonds
        else {
            out.geometry.Add(r, 2);
            out.bonds++;
        }
        RestraintRecord rb;
        rb.kind = static_cast<int>(RestraintKind::BSimilarity);
        rb.atom[0] = i;
        rb.atom[1] = j;
        const bool main = IsMainChain(*b.atoms[0]) && IsMainChain(*b.atoms[1]);
        rb.sigma = main ? B_KAPPA_MAIN_BOND : B_KAPPA_SIDE_BOND;
        out.adp.Add(rb, 2);
    }
    for (const gemmi::Topo::Angle &an : topo->angles) {
        if (has_h({an.atoms[0], an.atoms[1], an.atoms[2]}))
            continue;
        const int i = idx(an.atoms[0]), j = idx(an.atoms[1]), k = idx(an.atoms[2]);
        excluded[i].insert(k);
        excluded[k].insert(i);
        if (!any_refinable({i, j, k}) || !(an.restr->esd > 0))
            continue;
        RestraintRecord r;
        r.kind = static_cast<int>(RestraintKind::Angle);
        r.atom[0] = i;
        r.atom[1] = j;
        r.atom[2] = k;
        r.ideal = static_cast<float>(an.restr->value);
        r.sigma = static_cast<float>(an.restr->esd);
        out.geometry.Add(r, 3);
        out.angles++;
        RestraintRecord rb;
        rb.kind = static_cast<int>(RestraintKind::BSimilarity);
        rb.atom[0] = i;
        rb.atom[1] = k;
        const bool main = IsMainChain(*an.atoms[0]) && IsMainChain(*an.atoms[2]);
        rb.sigma = main ? B_KAPPA_MAIN_ANGLE : B_KAPPA_SIDE_ANGLE;
        out.adp.Add(rb, 2);
    }
    for (const gemmi::Topo::Torsion &t : topo->torsions) {
        const std::string &label = t.restr->label;
        if (has_h({t.atoms[0], t.atoms[1], t.atoms[2], t.atoms[3]}))
            continue;
        if (!(t.restr->esd > 0) || label.rfind("phi", 0) == 0 || label.rfind("psi", 0) == 0 ||
            label.rfind("C2e", 0) == 0 || label.rfind("C3e", 0) == 0)
            continue;
        const int a = idx(t.atoms[0]), b = idx(t.atoms[1]), c = idx(t.atoms[2]), d = idx(t.atoms[3]);
        if (!any_refinable({a, b, c, d}))
            continue;
        RestraintRecord r;
        r.kind = static_cast<int>(RestraintKind::Torsion);
        r.atom[0] = a;
        r.atom[1] = b;
        r.atom[2] = c;
        r.atom[3] = d;
        r.ideal = static_cast<float>(t.restr->value);
        r.sigma = static_cast<float>(t.restr->esd);
        r.period = t.restr->period;
        out.geometry.Add(r, 4);
        out.torsions++;
    }
    for (const gemmi::Topo::Chirality &ch : topo->chirs) {
        if (ch.restr->sign == gemmi::ChiralityType::Both || has_h({ch.atoms[0], ch.atoms[1], ch.atoms[2], ch.atoms[3]}))
            continue;
        const int c = idx(ch.atoms[0]), a1 = idx(ch.atoms[1]), a2 = idx(ch.atoms[2]), a3 = idx(ch.atoms[3]);
        if (!any_refinable({c, a1, a2, a3}))
            continue;
        const double volume = topo->ideal_chiral_abs_volume(ch);
        RestraintRecord r;
        r.kind = static_cast<int>(RestraintKind::Chiral);
        r.atom[0] = c;
        r.atom[1] = a1;
        r.atom[2] = a2;
        r.atom[3] = a3;
        r.ideal = static_cast<float>(ch.restr->sign == gemmi::ChiralityType::Negative ? -volume : volume);
        r.sigma = CHIRAL_SIGMA;
        out.geometry.Add(r, 4);
        out.chirals++;
    }
    for (const gemmi::Topo::Plane &p_all : topo->planes) {
        gemmi::Topo::Plane p = p_all;
        std::erase_if(p.atoms, [](const gemmi::Atom *a) { return a->is_hydrogen(); });
        if (p.atoms.size() < 4 || !(p.restr->esd > 0))
            continue;
        bool any = false;
        for (const gemmi::Atom *a : p.atoms)
            any = any || out.refinable[idx(a)];
        if (!any)
            continue;
        RestraintRecord r;
        r.kind = static_cast<int>(RestraintKind::Plane);
        r.atom[0] = static_cast<int>(out.geometry.plane_atoms.size());
        r.atom[1] = static_cast<int>(p.atoms.size());
        r.sigma = static_cast<float>(p.restr->esd);
        for (const gemmi::Atom *a : p.atoms)
            out.geometry.plane_atoms.push_back(idx(a));
        out.geometry.Add(r, r.atom[1]);
        out.planes++;
    }
    // and those three bonds away, whose distance the torsions and planes govern
    std::vector<std::set<int>> within3 = excluded;
    for (size_t i = 0; i < n; i++)
        for (int j : excluded[i])
            for (int k : bonded[j])
                within3[i].insert(k);
    out.excluded.resize(n);
    for (size_t i = 0; i < n; i++)
        out.excluded[i].assign(within3[i].begin(), within3[i].end());
    out.geometry.Finalize(n);
    out.metal_bonds.Finalize(n);
    out.adp.Finalize(n);
    return out;
}

namespace {

// The whole cells that bring the image of the atom at `pos` under `ft` nearest to the point at fractional `fi`.
gemmi::Vec3 NearestShift(const gemmi::UnitCell &cell, const gemmi::FTransform &ft, const gemmi::Fractional &fi,
                         const gemmi::Position &pos) {
    const gemmi::Fractional fj = ft.apply(cell.fractionalize(pos));
    return {std::round(fi.x - fj.x), std::round(fi.y - fj.y), std::round(fi.z - fj.z)};
}

// The image `ft` moved by `shift` whole cells, as a Cartesian x -> R x + t.
gemmi::Transform CartesianImage(const gemmi::UnitCell &cell, const gemmi::FTransform &ft, const gemmi::Vec3 &shift) {
    gemmi::Transform t;
    t.mat = cell.orth.mat.multiply(ft.mat).multiply(cell.frac.mat);
    t.vec = cell.orth.mat.multiply(ft.vec + shift);
    return t;
}

// ns.populate(false) for a crystal, the atoms' images and their cells worked out on `nthreads` threads: every cell gets
// the same marks in the same order (the atoms in model order, each atom's images in turn, as NeighborSearch::add_atom
// puts them).
void PopulateHeavyAtoms(gemmi::NeighborSearch &ns, size_t nthreads) {
    if (!ns.use_pbc) {
        ns.populate(false);
        return;
    }
    ns.include_h = false;
    struct Place {
        int chain, residue, atom;
    };
    std::vector<Place> places;
    for (int c = 0; c < static_cast<int>(ns.model->chains.size()); c++) {
        const gemmi::Chain &ch = ns.model->chains[c];
        for (int r = 0; r < static_cast<int>(ch.residues.size()); r++)
            for (int a = 0; a < static_cast<int>(ch.residues[r].atoms.size()); a++)
                if (!ch.residues[r].atoms[a].is_hydrogen())
                    places.push_back({c, r, a});
    }
    const gemmi::UnitCell &gcell = ns.grid.unit_cell;
    const size_t per = gcell.images.size() + 1;
    std::vector<size_t> cell(places.size() * per);
    std::vector<gemmi::Position> pos(places.size() * per);
    const int n = static_cast<int>(places.size());
    ParallelChunks(n, ThreadsForWork(n, nthreads, 4096), [&](int lo, int hi) {
        for (int k = lo; k < hi; k++) {
            const Place &p = places[k];
            const gemmi::Atom &atom = ns.model->chains[p.chain].residues[p.residue].atoms[p.atom];
            const gemmi::Fractional frac0 = gcell.fractionalize(atom.pos);
            for (size_t im = 0; im < per; im++) {
                const gemmi::Fractional frac =
                        (im == 0 ? frac0 : gemmi::Fractional(gcell.images[im - 1].apply(frac0))).wrap_to_unit();
                pos[k * per + im] = gcell.orthogonalize(frac);
                cell[k * per + im] = &ns.get_subcell(frac) - ns.grid.data.data();
            }
        }
    });
    // the marks into the cells, each run of cells on a thread, which walks all the marks in order for its own
    const size_t cells = ns.grid.data.size(), runs = ThreadsForWork(cell.size(), nthreads, 65536);
    ParallelFor(static_cast<int>(runs), nthreads, [&](int r) {
        const size_t lo = cells * r / runs, hi = cells * (r + 1) / runs;
        std::vector<size_t> count(hi - lo, 0);
        for (size_t c : cell)
            if (c >= lo && c < hi)
                count[c - lo]++;
        for (size_t c = lo; c < hi; c++)
            ns.grid.data[c].reserve(count[c - lo]);
        for (size_t i = 0; i < cell.size(); i++)
            if (cell[i] >= lo && cell[i] < hi) {
                const Place &p = places[i / per];
                const gemmi::Atom &atom = ns.model->chains[p.chain].residues[p.residue].atoms[p.atom];
                ns.grid.data[cell[i]].emplace_back(pos[i], atom.altloc, atom.element.elem, static_cast<short>(i % per),
                                                   p.chain, p.residue, p.atom);
            }
    });
}

// The pairs of atoms of `model`, symmetry mates and lattice translates included, closer than `reach` and not excluded, where at least one of
// the two is refinable, neither is a hydrogen and the two are not alternative conformations of each other: `make`
// turns each into a record (the image of j as x -> rot x + tran, Cartesian, and the distance), or says to leave it out.
// The search runs on `nthreads` threads; the list is in atom order whatever their number.
RestraintSet Contacts(const RefinementTopology &topo, gemmi::Model &model, const gemmi::UnitCell &cell_in,
                      const gemmi::SpaceGroup &sg, double reach, size_t nthreads,
                      const std::function<bool(int i, int j, double d, RestraintRecord &r)> &make) {
    std::optional<RefinementStage> sub("contacts.populate");
    gemmi::UnitCell cell = cell_in;
    cell.set_cell_images_from_spacegroup(&sg);
    gemmi::NeighborSearch ns(model, cell, std::max(reach, 5.0));
    PopulateHeavyAtoms(ns, nthreads);

    std::vector<std::vector<int>> first(model.chains.size());
    std::vector<gemmi::Position> pos;
    std::vector<char> absent;   // occupancy 0: an atom that is not there makes no contact
    for (size_t c = 0; c < model.chains.size(); c++)
        for (const gemmi::Residue &r : model.chains[c].residues) {
            first[c].push_back(static_cast<int>(pos.size()));
            for (const gemmi::Atom &a : r.atoms) {
                pos.push_back(a.pos);
                absent.push_back(!(a.occ > 0));
            }
        }

    // Per atom on a special position, the symmetry images of it the search lists: of the copies that coincide (the
    // site symmetry's cosets) only the first, so that a contact with it is listed once, not once per copy.
    std::vector<std::vector<char>> first_image(topo.special.size());
    for (size_t k = 0; k < topo.special.size(); k++) {
        const gemmi::Fractional f = cell.fractionalize(pos[topo.special[k].atom]);
        std::vector<gemmi::Fractional> seen = {f};
        first_image[k].assign(cell.images.size() + 1, 1);
        for (size_t m = 0; m < cell.images.size(); m++) {
            const gemmi::Fractional g = cell.images[m].apply(f);
            for (const gemmi::Fractional &q : seen) {
                const gemmi::Fractional d = g - q;
                const gemmi::Fractional w(d.x - std::round(d.x), d.y - std::round(d.y), d.z - std::round(d.z));
                if (cell.orthogonalize_difference(w).length() < SPECIAL_POSITION_TOLERANCE) {
                    first_image[k][m + 1] = 0;
                    break;
                }
            }
            if (first_image[k][m + 1])
                seen.push_back(g);
        }
    }
    auto special_of = [&](size_t a) -> const SpecialPosition * {
        return a < topo.special_index.size() && topo.special_index[a] >= 0 ? &topo.special[topo.special_index[a]]
                                                                            : nullptr;
    };

    // The atoms in blocks searched on the threads, each block's pairs listed in atom order; the blocks are
    // joined in order below, so the list is the same for any number of threads.
    sub.emplace("contacts.search");
    constexpr int BLOCKS = 64;
    std::vector<std::vector<RestraintRecord>> found(BLOCKS);
    ParallelFor(BLOCKS, nthreads, [&](int block) {
        const size_t lo = pos.size() * block / BLOCKS, hi = pos.size() * (block + 1) / BLOCKS;
        for (size_t i = lo; i < hi; i++) {
            if (topo.rider_parent[i] >= 0 || topo.element[i] == gemmi::El::H || absent[i])
                continue;
            const gemmi::Fractional fi = cell.fractionalize(pos[i]);
            ns.for_each(pos[i], '\0', reach, [&](gemmi::NeighborSearch::Mark &m, double) {
                const int j = first[m.chain_idx][m.residue_idx] + m.atom_idx;
                if (topo.rider_parent[j] >= 0 || topo.element[j] == gemmi::El::H || absent[j])
                    return;
                if (!topo.refinable[i] && !topo.refinable[j])
                    return;
                if (topo.altloc[i] && topo.altloc[j] && topo.altloc[i] != topo.altloc[j])
                    return;
                // j on a special position: one of its coinciding copies stands for them all
                if (const SpecialPosition *sj = special_of(j); sj != nullptr && !first_image[topo.special_index[j]][m.image_idx])
                    return;
                // The image of j nearest to i, as a Cartesian x -> R x + t.
                const gemmi::FTransform ft = ns.get_image_transformation(m.image_idx);
                const gemmi::Vec3 shift = NearestShift(cell, ft, fi, pos[j]);
                const bool same_copy = m.image_idx == 0 && shift.x == 0 && shift.y == 0 && shift.z == 0;
                // Within the copy itself: each pair once, the excluded ones left out. With any other copy
                // (a symmetry mate or a lattice translate): the pair is met again from j, so it is kept from
                // the lower atom only.
                if (same_copy && (static_cast<int>(i) >= j ||
                                  std::binary_search(topo.excluded[i].begin(), topo.excluded[i].end(), j)))
                    return;
                if (!same_copy && static_cast<int>(i) > j)
                    return;
                // An atom against its own image x -> T x is met again through T^-1, at the same distance:
                // the one of the two images that comes first in fractional coordinates is kept.
                if (static_cast<int>(i) == j) {
                    gemmi::Transform t = ft;
                    t.vec += shift;
                    const gemmi::Vec3 there = t.apply(fi), back = t.inverse().apply(fi);
                    for (int a = 0; a < 3; a++) {
                        if (back.at(a) < there.at(a) - 1e-6)
                            return;
                        if (back.at(a) > there.at(a) + 1e-6)
                            break;
                    }
                }
                const gemmi::Transform t = CartesianImage(cell, ft, shift);
                const gemmi::Position image(t.apply(pos[j]));
                // i on a special position: the site symmetry takes this contact onto as many others, the same one
                // in the asymmetric unit; the one whose partner comes first (Cartesian) is kept. No contact with its
                // own coinciding copies.
                if (const SpecialPosition *si = special_of(i)) {
                    if (static_cast<int>(i) == j && pos[i].dist(image) < SPECIAL_POSITION_TOLERANCE)
                        return;
                    for (const gemmi::Transform &op : si->ops) {
                        const gemmi::Position other(op.apply(image));
                        for (int a = 0; a < 3; a++) {
                            if (other.at(a) < image.at(a) - 1e-4)
                                return;
                            if (other.at(a) > image.at(a) + 1e-4)
                                break;
                        }
                    }
                }
                RestraintRecord r;
                r.atom[0] = static_cast<int>(i);
                r.atom[1] = j;
                for (int a = 0; a < 3; a++) {
                    for (int b = 0; b < 3; b++)
                        r.rot[3 * a + b] = static_cast<float>(t.mat[a][b]);
                    r.tran[a] = static_cast<float>(t.vec.at(a));
                }
                if (make(static_cast<int>(i), j, pos[i].dist(image), r))
                    found[block].push_back(r);
            });
        }
    });
    sub.emplace("contacts.join");
    // joined in block order, each record's two slots after the last one's (RestraintSet::Add), on the threads
    RestraintSet out;
    std::vector<size_t> start(BLOCKS + 1, 0);
    for (int b = 0; b < BLOCKS; b++)
        start[b + 1] = start[b] + found[b].size();
    out.records.resize(start[BLOCKS]);
    ParallelFor(BLOCKS, nthreads, [&](int b) {
        for (size_t k = 0; k < found[b].size(); k++) {
            RestraintRecord &r = out.records[start[b] + k];
            r = found[b][k];
            r.slot = static_cast<int>(2 * (start[b] + k));
        }
    });
    out.n_slots = static_cast<int>(2 * start[BLOCKS]);
    return out;
}

}  // namespace

std::vector<ModelNeighbour> AtomsNear(gemmi::NeighborSearch &ns, const gemmi::Model &model, const gemmi::Position &point,
                                      double radius) {
    const gemmi::UnitCell &cell = ns.grid.unit_cell;
    const gemmi::Fractional fp = cell.fractionalize(point);
    std::vector<ModelNeighbour> out;
    ns.for_each(point, '\0', radius, [&](gemmi::NeighborSearch::Mark &m, double) {
        const gemmi::Atom &a = model.chains[m.chain_idx].residues[m.residue_idx].atoms[m.atom_idx];
        const gemmi::FTransform ft = ns.get_image_transformation(m.image_idx);
        ModelNeighbour n;
        n.chain = m.chain_idx;
        n.residue = m.residue_idx;
        n.atom = m.atom_idx;
        n.image = CartesianImage(cell, ft, NearestShift(cell, ft, fp, a.pos));
        n.pos = gemmi::Position(n.image.apply(a.pos));
        n.distance = point.dist(n.pos);
        out.push_back(n);
    });
    // nearest first; equal distances in model order, so the list does not depend on the search's cells
    std::sort(out.begin(), out.end(), [](const ModelNeighbour &a, const ModelNeighbour &b) {
        return std::tie(a.distance, a.chain, a.residue, a.atom) < std::tie(b.distance, b.chain, b.residue, b.atom);
    });
    // the coinciding copies of an atom on a special position, once
    std::vector<ModelNeighbour> once;
    for (const ModelNeighbour &n : out)
        if (std::none_of(once.begin(), once.end(), [&](const ModelNeighbour &o) {
                return o.chain == n.chain && o.residue == n.residue && o.atom == n.atom &&
                       o.pos.dist(n.pos) < SPECIAL_POSITION_TOLERANCE;
            }))
            once.push_back(n);
    return once;
}

RestraintSet BuildRepulsions(const RefinementTopology &topo, gemmi::Model &model, const gemmi::UnitCell &cell,
                             const gemmi::SpaceGroup &sg, double margin, size_t nthreads) {
    float max_radius = 0;
    for (float r : topo.vdw_radius)
        max_radius = std::max(max_radius, r);
    return Contacts(topo, model, cell, sg, 2 * max_radius + margin, nthreads,
                    [&](int i, int j, double d, RestraintRecord &r) {
                        float d0 = topo.vdw_radius[i] + topo.vdw_radius[j];
                        if (topo.metal[i] || topo.metal[j]) {
                            const gemmi::El other = topo.element[topo.metal[i] ? j : i];
                            if (other == gemmi::El::N || other == gemmi::El::O || other == gemmi::El::S)
                                d0 = METAL_CONTACT;
                        } else if (topo.hbond[i] && topo.hbond[j])
                            d0 = HBOND_CONTACT;
                        if (!(d < d0 + margin))
                            return false;
                        r.kind = static_cast<int>(RestraintKind::Repulsion);
                        r.ideal = d0;
                        r.sigma = REPULSION_SIGMA;
                        return true;
                    });
}

RestraintSet BuildBContacts(const RefinementTopology &topo, gemmi::Model &model, const gemmi::UnitCell &cell,
                            const gemmi::SpaceGroup &sg, size_t nthreads) {
    return Contacts(topo, model, cell, sg, B_CONTACT_DISTANCE, nthreads, [&](int i, int j, double d, RestraintRecord &r) {
        if (i == j || !(d < B_CONTACT_DISTANCE))
            return false;
        r.kind = static_cast<int>(RestraintKind::BSimilarity);
        r.sigma = B_KAPPA_CONTACT;
        return true;
    });
}

void PlaceRidingHydrogens(RefinementTopology &topo, size_t nthreads) {
    gemmi::Topo &t = *topo.topo;
    if (!topo.h_planned) {
        for (int c = 0; c < static_cast<int>(t.chain_infos.size()); c++)
            for (int r = 0; r < static_cast<int>(t.chain_infos[c].res_infos.size()); r++)
                topo.h_residues.emplace_back(c, r);
        // a hydrogen is placed from each heavy atom bonded to it, the last one winning
        std::unordered_map<const gemmi::Atom *, int> heavy;
        bool one = true;
        for (const gemmi::Topo::Bond &b : t.bonds)
            for (int k = 0; k < 2; k++)
                if (b.atoms[k]->is_hydrogen() && !b.atoms[1 - k]->is_hydrogen() && ++heavy[b.atoms[k]] > 1)
                    one = false;
        topo.h_side_by_side = one;
        topo.h_planned = true;
    }
    if (!topo.h_side_by_side) {
        gemmi::place_hydrogens_on_all_atoms(t);
        return;
    }
    const int n = static_cast<int>(topo.h_residues.size());
    ParallelChunks(n, ThreadsForWork(n, nthreads, 64), [&](int lo, int hi) {
        for (int k = lo; k < hi; k++) {
            const gemmi::Topo::ChainInfo &ci = t.chain_infos[topo.h_residues[k].first];
            gemmi::place_hydrogens_on_residue(t, ci, ci.res_infos[topo.h_residues[k].second]);
        }
    });
}

GeometryStatistics MeasureGeometry(const RestraintSet &geometry, const RestraintSet &repulsions,
                                   const std::vector<std::array<double, 4>> &xyzb, const RestraintSet *metal_bonds) {
    GeometryStatistics s;
    if (metal_bonds != nullptr) {
        double sm = 0, zm = 0;
        for (const RestraintRecord &r : metal_bonds->records) {
            const double d = RestraintValue(*metal_bonds, r, xyzb) - r.ideal;
            sm += d * d;
            zm += d * d / (double(r.sigma) * r.sigma);
            s.metal_bonds++;
        }
        s.rmsd_metal = s.metal_bonds > 0 ? std::sqrt(sm / s.metal_bonds) : 0;
        s.rmsz_metal = s.metal_bonds > 0 ? std::sqrt(zm / s.metal_bonds) : 0;
    }
    double sb = 0, sa = 0, sc = 0, zb = 0, za = 0;
    int nc = 0;
    for (const RestraintRecord &r : geometry.records) {
        const RestraintKind kind = static_cast<RestraintKind>(r.kind);
        if (kind == RestraintKind::Bond) {
            const double d = RestraintValue(geometry, r, xyzb) - r.ideal;
            sb += d * d;
            zb += d * d / (double(r.sigma) * r.sigma);
            s.bonds++;
        } else if (kind == RestraintKind::Angle) {
            const double d = RestraintValue(geometry, r, xyzb) - r.ideal;
            sa += d * d;
            za += d * d / (double(r.sigma) * r.sigma);
            s.angles++;
        } else if (kind == RestraintKind::Chiral) {
            const double d = RestraintValue(geometry, r, xyzb) - r.ideal;
            sc += d * d;
            nc++;
        }
    }
    for (const RestraintRecord &r : repulsions.records)
        if (RestraintValue(repulsions, r, xyzb) < r.ideal - 0.4)
            s.clashes++;
    s.rmsd_bonds = s.bonds > 0 ? std::sqrt(sb / s.bonds) : 0;
    s.rmsd_angles = s.angles > 0 ? std::sqrt(sa / s.angles) : 0;
    s.rmsd_chirals = nc > 0 ? std::sqrt(sc / nc) : 0;
    s.rmsz_bonds = s.bonds > 0 ? std::sqrt(zb / s.bonds) : 0;
    s.rmsz_angles = s.angles > 0 ? std::sqrt(za / s.angles) : 0;
    return s;
}
