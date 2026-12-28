// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <cmath>
#include <limits>
#include <algorithm>
#include <cctype>
#include <map>
#include <sstream>

#include <spdlog/fmt/fmt.h>

#include "../common/JFJochMath.h"   // PI - M_PI is not portable to MSVC
#include "../common/GitInfo.h"
#include "../common/time_utc.h"
#include "../image_analysis/SensorAbsorption.h"
#include "../image_analysis/indexing/SweepCoverage.h"
#include "../image_analysis/scale_merge/AnisotropyAnalysis.h"
#include "../image_analysis/scale_merge/Merge.h"
#include "../image_analysis/scale_merge/SearchSpaceGroup.h"
#include "../image_analysis/scale_merge/TranslationalNCS.h"
#include "../image_analysis/scale_merge/TwinningAnalysis.h"

#include "ResultReport.h"

namespace {
    // The version of this file format. Bumped when a key is renamed or removed, a table column moves,
    // or a reason code changes meaning - a consumer can gate on it.
    // 8: SUMMARY section with VERDICT / PATHOLOGY_FLAGS; sections renumbered 1-5 with no holes;
    //    pipeline-internal keys and the long explanatory blocks moved behind --developer.
    // 9: FLIGHT_PATH / FLIGHT_PATH_WILSON_B in section 1 - the medium the beam flew through, which
    //    no file states and the run therefore assumes, and what assuming it was worth.
    // 10: the TNCS_* block in section 4 - translational pseudo-symmetry, which nothing measured
    //    before, and the UNDECLARED_LATTICE_TRANSLATION it reports instead where the data are
    //    exactly invariant under the vector it found.
    // 11: L_TEST_VS_TNCS beside <|L|> - whether the pseudo-symmetry above biased the L-test, and
    //    whether choosing the partner reflections differently could repair it.
    // 13: CC_MODEL_* in section 5 - the correlation of the merged intensities with the placed model,
    //    by resolution shell, which only a run given a model can report.
    // 14: R_MODEL / R_MODEL_SHELL_SCALED / MODEL_RADIAL_MISFIT in section 5 - R over all the
    //    reflections, with and without one free scale per shell, and the size of that rescale.
    //    R_WORK and R_FREE are unchanged and still describe the model the maps were made from.
    // 15: TWINNING_VERDICT gains NOT_READABLE (<|L|> outside its physical range); ICE_* keys,
    //    UNDECLARED_LATTICE_TRANSLATION_PCT and INDEXING_AMBIGUITY_OPERATORS; INDEXING_RATE is a
    //    --developer key on rotation runs; POWDER_ICE_* / POWDER_NON_ICE_SPOT_FRACTION;
    //    the ICE_RINGS and POWDER_RINGS flags.
    // 16: FILE_DIRECT_BEAM / BACKGROUND_DIRECT_BEAM / BEAM_CENTRE_SHIFT / BEAM_CENTRE_TOLERANCE in
    //    section 1 and the BEAM_CENTRE_OFF flag - the file's beam centre against the refined one;
    //    the XDS GEOMETRY KEYWORDS section; OVERLOADED_* / OVERLAPPED_* and the OVERLOADS / OVERLAPS flags.
    // 17: INDEXING_AMBIGUITY_RESOLVED and the AMBIGUITY_* keys in section 2 - serial stills, the
    //    indexing ambiguity resolved from the data alone (or measured against the reference's answer).
    // 18: stills report their error model as ERROR_MODEL_A / _B / _C (C the partiality term) and no
    //    ISA (nor ISa in the summary's Signal row); no R_MERGE / R_MEAS / R_PIM (nor REFRES_R_MEAS)
    //    and no R_merge / R_meas / R_pim columns in their shell tables.
    // 19: on rotation, CC_HALF, CC_STAR, REFRES_CC_HALF and the CC1/2 / CC* columns of the shell tables
    //    (and the mmCIF) are the standard unweighted Pearson of the half-set means, as XDS, Aimless and
    //    DIALS report it; before, each reflection was weighted by its frames' scale (cc_weight), which
    //    is now internal only (the automatic cut and FITTED_RESOLUTION). Stills were already unweighted.
    // 20: SPACE_GROUP_ACHIRAL_ALTERNATIVES beside SPACE_GROUP_ALTERNATIVES - the groups with a mirror
    //    or an inversion centre that a written Sohncke group's absences fit as well;
    //    POWDER_RINGS_ON_OWN_LATTICE, and the POWDER_RINGS warning naming the crystal's own phase where
    //    the rings sit at its d-spacings; TWINNING_VERDICT is NOT_READABLE, with no warning, below 50
    //    L-test pairs and 50 second-moment reflections.
    // 8: every line that is not `KEY= value` and not blank starts with `#`, warnings included
    //    (`# WARNING:`); the header gains RUGNUX_DOWNLOAD and BUILD_CXX_FLAGS, and RUGNUX_GIT is
    //    the full build-time hash.
    //
    // The entries above are the format's history; the constant counts RELEASES, not entries, and
    // is bumped ONCE PER RELEASE BRANCH. A reader only ever meets what was built from main, so a
    // second bump inside an rc branch numbers a format no one received. Several entries above were
    // written on branches that shipped together, which is why there are more of them than there
    // are versions - that is the convention working, not the constant lagging.
    constexpr int REPORT_VERSION = 8;

    const char *BANNER = " ******************************************************************************";

    // Advisory, not a decision: part of the half-integer class rocks like Bragg reflections (at least 2%
    // of the lattice's, three standard errors clear), or the class stands clear of its null. Most of the
    // battery sets it names are correct sub-cells with real but weak half-integer intensity - the
    // depositor's call as much as the data's, which is why it is a prompt to check.
    // Either reading of the class is evidence the run holds: its rocking part, significant on its own
    // standard error, or a class standing clear of the six empty ones out to the limit
    // (DoubledCellWorthMerging, SupercellClass::occupied). Neither asks the class's mean I/sigma: a
    // class can be far below one per reflection and still rock at 9.0 +- 0.5% of the lattice. Measured
    // on simulated crystals whose true cell is the doubled one and whose run answered in the half cell,
    // a bound of 0.5 on that I/sigma left 5 of them unflagged at rocking parts of 3.8-9.0%, and the
    // rocking part alone 3 more whose class stands clear of its null at 0.3-1.2%; no simulated crystal
    // without a superstructure reads either.
    // What the rotation merge's ice-ring verdicts left out of the merge: a rejected band loses every merged
    // reflection in it. Counted over the bands of rings within the written resolution, and as a share of the
    // unique reflections the merge could hold there - the completeness it would have had without the rejection
    // less the one it has.
    struct IceRejected {
        int bands = 0;
        int64_t unique = 0;
        std::optional<double> completeness_pct;
    };

    IceRejected IceRejectedOf(const ProcessResult &result) {
        IceRejected out;
        const auto &o = result.merge_statistics.overall;
        for (const auto &z : result.ice_ring_verdicts)
            if (z.action == IceRingAction::Reject && !(o.d_min > z.ring_d)) {
                ++out.bands;
                out.unique += z.n;
            }
        if (result.has_merge_statistics && o.possible_unique_reflections > 0)
            out.completeness_pct = 100.0 * static_cast<double>(out.unique) / o.possible_unique_reflections;
        return out;
    }

    std::string IceRejectedSentence(const IceRejected &r) {
        if (r.unique == 0)
            return "No band was rejected.";
        return fmt::format("{} band{} rejected: their {} unique\n reflections are not in the merge{}.", r.bands,
                           r.bands == 1 ? " was" : "s were", r.unique, r.completeness_pct
                                     ? fmt::format(", {:.1f}% of the completeness to the resolution written",
                                                   *r.completeness_pct) : "");
    }

    bool SupercellPossible(const ProcessResult::SupercellClass &sc) {
        return (sc.rock_pct >= 2.0 && sc.rock_pct > 3.0 * sc.rock_se_pct) || !sc.occupied.empty();
    }

    // A warning is a prompt to check, so it fires wherever SupercellPossible does - including on correct
    // sub-cells with weak ordered intensity, or with further lattice domains whose spots land on the
    // half-integer nodes (on the rc173 battery 13 of the 15 it names refine normally in the sub-cell, at
    // rocking parts of 2.1-16.2%; the two accepted doubled cells read 4.2% and 29.1%, and nothing measured
    // here separates the first from the sub-cells). The wording says which reading it may be.
    // Every translation the analysis admits (from 75% of the origin) is warned about. An undeclared
    // centring reads 83-102% (TranslationalNCS.cpp); on the rc173 battery the only two admitted vectors
    // read 79% and 85%, on crystals that refine normally in the cell as it stands - so below this the
    // wording names a very strong pseudo-translation as the other reading, and refinement decides.
    constexpr double LATTICE_TRANSLATION_WORDING_PCT = 90.0;


    // The physical range of <|L|>: 0.5 untwinned, 0.375 a perfect twin, whatever the twin law. A
    // reading outside it is not a twin fraction - tNCS, anisotropy, overlapping reflections of a long
    // cell or too few reflections distort the statistic. Above 0.5 the battery reads up to 0.54 on
    // pseudo-centred crystals, so the upper bound leaves that room.
    bool LTestOutsidePhysicalRange(double mean_abs_l) {
        return mean_abs_l < 0.375 || mean_abs_l > 0.55;
    }

    // Rings off the hexagonal-ice positions holding at least this share of the pre-scan's spots are
    // warned about (POWDER_RINGS). Low on purpose: a warning is a prompt to look at the pattern. The
    // detection itself already needs 5% of the spots in rings.
    constexpr double RING_WARNING_SPOT_FRACTION = 0.05;

    // Degraded ranges that together cover less than this share of the sweep - a frame or two - are listed
    // in the table and the summary but not warned about. On the rc173 battery 4 of the 77 sets the warning
    // fired on were below it (0.4-0.6% of the sweep).
    constexpr double SWEEP_GAPS_WARNING_FRACTION = 0.01;

    // The beam centre is warned about beyond this many times what the geometry needs of it
    // (BEAM_CENTRE_TOLERANCE); between one and this many times the summary states it without a warning.
    // At one times the tolerance 107 of the 250 battery sets fired - most headers are a few pixels off.
    constexpr double BEAM_CENTRE_WARNING_NEEDS = 3.0;

    // Overloads are warned about from this share of the integrated reflections, or of those coarser than
    // OVERLOAD_LOW_RES_A, where a handful already takes the strongest low-resolution terms. Low on purpose:
    // the strong-diffraction in-house sweep reads 0.017% and 0.42%, and its merge drops 0.12% of its
    // rocking events; an ordinary sweep with a few hundred overloaded partials reads 0.001% and 0.012%.
    constexpr double OVERLOAD_WARNING_PCT = 0.05;
    constexpr double OVERLOAD_LOW_RES_WARNING_PCT = 0.25;

    // Overlapping spots are warned about from this share of the predicted reflections left with less
    // than --overlap-minpk of their profile their own - the ones XDS's MINPK would reject.
    constexpr double OVERLAP_WARNING_PCT = 1.0;

    // The non-Sohncke groups of the adopted Sohncke group's Laue class and centring that extinguish
    // exactly what it does - F432's F-43m and Fm-3m, P2's Pm and P2/m. The search never offers them
    // (a Sohncke group is written whenever nothing extinguished demands more, and nothing measured
    // on intensities separates these from it), so a sample that is not chiral - a salt, a small
    // molecule - is refined in one of them. Read off the groups themselves: the same absences over
    // every hkl in a box, in the adopted group's own setting; one setting per group number.
    std::vector<gemmi::SpaceGroup> AchiralAlternatives(const gemmi::SpaceGroup &sg) {
        std::vector<gemmi::SpaceGroup> out;
        if (!sg.is_sohncke())
            return out;
        const auto signature = [](const gemmi::GroupOps &ops) {
            std::vector<bool> absent;
            for (int h = -4; h <= 4; ++h)
                for (int k = -4; k <= 4; ++k)
                    for (int l = -4; l <= 4; ++l)
                        absent.push_back(ops.is_systematically_absent({h, k, l}));
            return absent;
        };
        const auto ops = sg.operations();
        const auto sig = signature(ops);
        for (const auto &cand : gemmi::spacegroup_tables::main) {
            if (cand.is_sohncke() || cand.laue_class() != sg.laue_class() || cand.centring_type() != sg.centring_type()
                || std::any_of(out.begin(), out.end(), [&](const gemmi::SpaceGroup &o) { return o.number == cand.number; }))
                continue;
            const auto cops = cand.operations();
            // The rotations of the Laue class the Sohncke group's own rotations generate, in this setting:
            // a group whose proper rotations are not a supergroup of the adopted ones is another claim.
            if (cops.order() % ops.order() != 0 || signature(cops) != sig)
                continue;
            out.push_back(cand);
        }
        return out;
    }

    // How many of the powder rings lie at d-spacings this lattice itself diffracts at, and how much
    // of the rings' d range those d-spacings cover at the matching tolerance. A tiny high-symmetry
    // cell puts EVERY reflection of the crystal on a few d-spacings, and so do its other grains and
    // any powder of the same phase, so rings at those d-spacings are the same phase as the crystal -
    // they say "more crystals", not "another phase". Rings are matched within 1% of d; the lattice's
    // d-spacings are those of the reflections its centering allows. The coverage is what the match
    // is worth: an ordinary small-molecule cell diffracts at nearly every d (coverage ~1, every ring
    // matches by construction), a 44 A^3 cubic cell at a few dozen (coverage ~0.3, a match means it).
    struct RingsOnLattice {
        size_t matched = 0;
        double coverage = 0.0;   // share of the rings' log-d range within 1% of a lattice d-spacing
    };
    RingsOnLattice RingsOnOwnLattice(const std::vector<float> &rings_q_recipA, const UnitCell &cell, char centering) {
        RingsOnLattice out;
        if (rings_q_recipA.empty())
            return out;
        const gemmi::UnitCell gc = cell;
        const auto [q_lo, q_hi] = std::minmax_element(rings_q_recipA.begin(), rings_q_recipA.end());
        const double d_min = 2.0 * PI / *q_hi * 0.98, d_max = 2.0 * PI / *q_lo * 1.02;
        gemmi::GroupOps ops;
        ops.sym_ops = {gemmi::Op::identity()};
        ops.cen_ops = gemmi::centring_vectors(centering);
        std::vector<double> d_lattice;
        const int hmax = static_cast<int>(std::ceil(std::max({cell.a, cell.b, cell.c}) / d_min));
        for (int h = -hmax; h <= hmax; ++h)
            for (int k = -hmax; k <= hmax; ++k)
                for (int l = -hmax; l <= hmax; ++l) {
                    if ((h == 0 && k == 0 && l == 0) || ops.is_systematically_absent({h, k, l}))
                        continue;
                    if (const double d = gc.calculate_d({h, k, l}); d >= d_min)
                        d_lattice.push_back(d);
                }
        for (const float q : rings_q_recipA) {
            const double d = 2.0 * PI / q;
            if (std::any_of(d_lattice.begin(), d_lattice.end(),
                            [&](double dl) { return std::fabs(dl - d) < 0.01 * d; }))
                ++out.matched;
        }
        // Coverage: the union of the +-1% windows (0.02 wide in log d) over the rings' range.
        std::vector<double> logd;
        for (const double dl : d_lattice)
            if (dl <= d_max)
                logd.push_back(std::log(dl));
        std::sort(logd.begin(), logd.end());
        double covered = 0.0, last_hi = -std::numeric_limits<double>::infinity();
        for (const double x : logd) {
            const double lo = std::max(x - 0.01, last_hi), hi = x + 0.01;
            if (hi > lo)
                covered += hi - lo;
            last_hi = std::max(last_hi, hi);
        }
        out.coverage = std::min(1.0, covered / std::log(d_max / d_min));
        return out;
    }

    // Whether <|L|> - on the merge reported, or on the one the space-group search was given - reads
    // outside its physical range. Then no twin verdict is read from it, in either direction.
    bool TwinStatisticsAbnormal(const ProcessResult &r) {
        const auto abnormal = [](const TwinningAnalysisResult &t) {
            return t.l_test_pairs >= MIN_TWIN_STATISTIC_PAIRS && !t.l_test_contaminated_by_tncs
                   && LTestOutsidePhysicalRange(t.mean_abs_l);
        };
        return abnormal(r.twinning) || (r.pre_promotion_twinning && abnormal(*r.pre_promotion_twinning));
    }

    // Serial stills whose cell and group admit an alternative indexing: how the data resolved it
    // (ReferenceFreeReindex.h). The crystals it left in the wrong indexing read, in the merge, exactly as a
    // partial twin by the ambiguity operator reads - one still cannot tell the two apart - so the twin row
    // points here when it finds one.
    std::string StillsAmbiguityEvidence(const ProcessResult &r) {
        return fmt::format("resolved {}: {} of {} crystals {}; the chosen indexing ahead of the best other by "
                           "{:.1f} sigma (median), {:.0f}% of the crystals decided at over 3 sigma",
                           r.ambiguity_reference_free_applied ? "from the data" : "against the reference",
                           r.ambiguity_reindexed, r.ambiguity_crystals,
                           r.ambiguity_reference_free_applied
                                   ? "reindexed" : "put by the data into another indexing than the reference alone would",
                           r.ambiguity_separation_sigma, 100.0 * r.ambiguity_decided_fraction);
    }

    // What a pseudo-translation asks of the user is to declare it to a molecular-replacement search. Where
    // this run placed a model, that is done: the sentence saying how, else empty.
    std::string TncsHandledByModel(const ProcessResult &r) {
        if (r.model_placement == "MR")
            return fmt::format("Molecular replacement here placed {} copies with it (MODEL_PLACEMENT= MR,\n"
                               " MR_COPIES), so no search is left to declare it to.",
                               r.model_prior->candidates[r.model_prior->chosen].copies);
        if (r.model_placement == "RIGID_BODY")
            return "The model given was placed with its copies (MODEL_PLACEMENT= RIGID_BODY),\n"
                   " so no search is left to declare it to.";
        return "";
    }

    std::string TwinVerdict(const ProcessResult &r) {
        if (!TwinStatisticsAbnormal(r)) {
            std::string v = TwinningVerdictLine(r.twinning);
            if (r.merge_statistics.stills && r.ambiguity_reference_free && r.twinning.twinning_suspected)
                v += "; crystals the indexing ambiguity left mis-indexed read the same here as a twinned crystal "
                     "population (see Indexing ambiguity)";
            return v;
        }
        std::string l = fmt::format("<|L|> {:.3f}", r.twinning.mean_abs_l);
        if (r.pre_promotion_twinning)
            l += fmt::format(", {:.3f} before the space-group search", r.pre_promotion_twinning->mean_abs_l);
        return fmt::format("not readable ({}: outside the 0.375-0.5 any twin fraction gives, so the "
                           "intensity statistics are distorted - by tNCS, anisotropy, overlapping reflections "
                           "of a long cell or too few reflections - and say nothing about twinning)", l);
    }

    // Domains of the crystal itself - misoriented, turned by 180 deg, or holding a segment of the sweep -
    // that together hold at least this share of the non-ice spot intensity are worth the user's look. A
    // related cell is a question about the crystal's own cell (left to the supercell keys), and an
    // unrelated cell is as often a wrong main lattice or tNCS as a second crystal: both are listed, not
    // warned about. On 200 battery rotation sets this names 25.
    constexpr double MULTIPLE_LATTICES_INTENSITY_PCT = 10.0;

    bool CountsAsDomain(const LeftoverLattice &l) {
        return l.kind == LeftoverLatticeKind::Domain || l.kind == LeftoverLatticeKind::TwinDomain
               || l.kind == LeftoverLatticeKind::Segmented;
    }

    double DomainIntensityPct(const LeftoverLatticeCensus &c) {
        double pct = 0.0;
        for (const auto &l : c.lattices)
            if (CountsAsDomain(l))
                pct += l.intensity_pct;
        return pct;
    }

    // The main lattice holds less than half of the non-ice spots, and a further lattice that is not a
    // domain of it shares two of its axes: what such a census looks like when the main lattice has one
    // axis wrong - its spots along that row split into several leftover lattices of the same two
    // axes and a different third. A prompt to check, not a gate; on 248 battery sets it names a
    // handful, most of them right.
    constexpr double FEW_SPOTS_MAIN_PCT = 50.0;
    constexpr double SHARED_AXIS_TOLERANCE = 0.02;

    bool SharesTwoAxes(const UnitCell &main, const UnitCell &other) {
        const float m[3] = {main.a, main.b, main.c};
        bool used[3] = {false, false, false};
        int shared = 0;
        for (const float o : {other.a, other.b, other.c})
            for (int i = 0; i < 3; i++)
                if (!used[i] && std::abs(o - m[i]) <= SHARED_AXIS_TOLERANCE * m[i]) {
                    used[i] = true;
                    shared++;
                    break;
                }
        return shared == 2;
    }

    std::string LeftoverLatticeLine(const LeftoverLattice &l) {
        switch (l.kind) {
            case LeftoverLatticeKind::Domain:
                // A few degrees is one crystal split in two; tens of degrees is a second crystal.
                return fmt::format("{}, {:.1f} deg from the main lattice",
                                   l.misorientation_deg > 10.0 ? "second crystal" : "split crystal",
                                   l.misorientation_deg);
            case LeftoverLatticeKind::TwinDomain:
                return fmt::format("non-merohedral twin domain, {:.1f} deg from the main lattice",
                                   l.misorientation_deg);
            case LeftoverLatticeKind::Segmented:
                return fmt::format("same cell {:.1f} deg away, in part of the sweep only (the crystal in "
                                   "the beam changes)", l.misorientation_deg);
            case LeftoverLatticeKind::RelatedCell:
                return fmt::format("a cell {:.2f} x the volume of the main one", l.volume_ratio);
            default:
                return "an unrelated cell";
        }
    }

    std::string CellString(const UnitCell &c) {
        return fmt::format("{:.3f} {:.3f} {:.3f} {:.3f} {:.3f} {:.3f}", c.a, c.b, c.c,
                           c.alpha, c.beta, c.gamma);
    }

    // The other crystal form as a -C argument, for the hint to process it.
    std::string OtherFormHint(const OtherCellForm &f) {
        if (!f.cell)
            return "";
        const UnitCell &c = *f.cell;
        return fmt::format("process it with -C \"{:.2f},{:.2f},{:.2f},{:.2f},{:.2f},{:.2f}\"", c.a, c.b, c.c,
                           c.alpha, c.beta, c.gamma);
    }

    // Which reciprocal axis a principal anisotropy direction lies along. The tensor is fitted on
    // s = frac.mat * (h,k,l), so in that Cartesian frame a*, b*, c* are the rows of frac.mat and the
    // eigenvector is named by whichever it makes the smallest angle with. The label is exact in every
    // Laue class the tensor has a free direction in except triclinic; the cosine says how well it fits.
    std::string ReciprocalAxisLabel(const UnitCell &cell, const double v[3]) {
        static const char *NAME[3] = {"a*", "b*", "c*"};
        const gemmi::UnitCell gc = cell;
        int best = 0;
        double best_cos = -1.0;
        for (int i = 0; i < 3; ++i) {
            const gemmi::Vec3 axis = gc.frac.mat.left_multiply(
                    gemmi::Vec3(i == 0 ? 1.0 : 0.0, i == 1 ? 1.0 : 0.0, i == 2 ? 1.0 : 0.0));
            const double len = axis.length();
            if (!(len > 0.0))
                continue;
            const double c = std::fabs((axis.x * v[0] + axis.y * v[1] + axis.z * v[2]) / len);
            if (c > best_cos) {
                best_cos = c;
                best = i;
            }
        }
        return fmt::format("{} (cos {:.2f})", NAME[best], best_cos);
    }

    // ------------------------------------------------------------------ document builders
    // Small constructors, so the body below reads as a list of what the report SAYS rather than as a
    // list of how it is punctuated. Each fills the typed field beside the text, so a rendering that
    // is not text does not have to parse the string back.

    ReportEntry KeyText(const char *key, std::string value, bool dev = false) {
        ReportEntry e;
        e.key = key;
        e.value.type = ReportValue::Type::Text;
        e.value.text = std::move(value);
        e.developer_only = dev;
        return e;
    }

    ReportEntry KeyEnum(const char *key, const std::string &value,
                        std::vector<std::string> domain, bool dev = false) {
        ReportEntry e = KeyText(key, value, dev);
        e.value.type = ReportValue::Type::Enumerated;
        e.value.domain = std::move(domain);
        return e;
    }

    ReportEntry KeyBool(const char *key, bool value, bool dev = false) {
        ReportEntry e = KeyEnum(key, value ? "TRUE" : "FALSE", {"TRUE", "FALSE"}, dev);
        e.value.type = ReportValue::Type::Boolean;
        e.value.boolean = value;
        return e;
    }

    ReportEntry KeyInt(const char *key, int64_t value, bool dev = false) {
        ReportEntry e;
        e.key = key;
        e.value.type = ReportValue::Type::Integer;
        e.value.integer = value;
        e.value.text = std::to_string(value);
        e.developer_only = dev;
        return e;
    }

    // The format is passed in because the spelling of a number is part of the interface: a consumer
    // that greps R_MEAS gets four decimals whatever a renderer would rather do with it.
    ReportEntry KeyReal(const char *key, double value, const char *format, bool dev = false) {
        ReportEntry e;
        e.key = key;
        e.value.type = ReportValue::Type::Real;
        e.value.real = value;
        e.value.text = fmt::format(fmt::runtime(format), value);
        e.developer_only = dev;
        return e;
    }

    ReportEntry Prose(std::string text, bool dev = false) {
        ReportEntry e;
        e.kind = ReportEntry::Kind::Prose;
        e.prose = std::move(text);
        e.developer_only = dev;
        return e;
    }

    // A paragraph that exists only because the long version of the same point moved to --developer.
    ReportEntry ProseDefaultOnly(std::string text) {
        ReportEntry e = Prose(std::move(text));
        e.default_only = true;
        return e;
    }

    ReportEntry Blank() {
        ReportEntry e;
        e.kind = ReportEntry::Kind::Blank;
        return e;
    }

    void Add(ReportSection &s, ReportEntry e) { s.entries.push_back(std::move(e)); }

    void Warn(ReportDocument &doc, const char *code, std::string text, bool dev = false) {
        doc.warnings.push_back({code, std::move(text), dev});
    }

    // Completeness over the shells the fit says carry signal, which is not the same number as the
    // overall completeness: the resolution cut is deliberately generous, so the outer shells dilute
    // the denominator with reciprocal space the detector only reaches in its corners. Users compare
    // the overall figure against another program's and conclude data were lost.
    struct CompletenessInRange {
        bool measured = false;
        double percent = 0.0;
        double d_min = 0.0;
    };

    CompletenessInRange CompletenessTo(const MergeStatistics &ms, double d_min_limit) {
        CompletenessInRange out;
        int64_t unique = 0, possible = 0;
        for (const auto &sh : ms.shells) {
            if (sh.d_min < d_min_limit)
                continue;
            unique += sh.unique_reflections;
            possible += sh.possible_unique_reflections;
            out.d_min = sh.d_min;
        }
        if (possible > 0) {
            out.measured = true;
            out.percent = 100.0 * static_cast<double>(unique) / static_cast<double>(possible);
        }
        return out;
    }

    // The reference-range table of --report-resolution, with the columns of the run's own. A shell
    // finer than the run's own limit holds nothing BY THE RUN'S DECISION, and says so in words rather
    // than as a row of zeros, so a reader cannot take it for a measured total failure.
    std::string ReferenceShellTable(const MergeStatistics &rs, double own_d_min) {
        std::ostringstream o;
        const bool r_factors = !rs.stills;
        o << "\n" << ShellTableHeader(r_factors) << "\n" << ShellTableRule(r_factors) << "\n";
        for (const auto &sh : rs.shells) {
            if (sh.unique_reflections == 0) {
                if (sh.d_max <= own_d_min)
                    o << fmt::format("  {:8.2f}  past the run's own limit of {:.2f} A: not merged ({} possible)\n",
                                     sh.d_min, own_d_min, sh.possible_unique_reflections);
                continue;
            }
            o << fmt::format("  {:8.2f} ", sh.d_min) << ShellTableRow(sh, r_factors);
            if (sh.d_min < own_d_min)
                o << fmt::format("  <- the run's own limit, {:.2f} A, is inside this shell", own_d_min);
            o << "\n";
        }
        o << ShellTableRule(r_factors) << "\n";
        o << fmt::format("  {:>8s} ", "Overall") << ShellTableRow(rs.overall, r_factors) << "\n";
        o << SerialShellTable(rs);
        return o.str();
    }

    // The per-hand (FRIEDEL'S_LAW=FALSE) table, in the columns of the run's own.
    std::string PerHandShellTable(const AnomalousMergeStatistics &ph) {
        std::ostringstream o;
        o << "\n" << ShellTableHeader() << "\n" << ShellTableRule() << "\n";
        for (const auto &sh : ph.shells) {
            if (sh.unique_reflections == 0) continue;
            o << fmt::format("  {:8.2f} ", sh.d_min) << sh << "\n";
        }
        o << ShellTableRule() << "\n";
        o << fmt::format("  {:>8s} ", "Overall") << ph.overall << "\n";
        return o.str();
    }

    // The ANOM_* / ANOM_REFRES_* keys of one per-hand table.
    void AddPerHandKeys(ReportSection &s, const AnomalousMergeStatistics &ph, const std::string &prefix) {
        const auto &po = ph.overall;
        Add(s, KeyInt((prefix + "UNIQUE_REFLECTIONS").c_str(), po.unique_reflections));
        Add(s, KeyInt((prefix + "TOTAL_OBSERVATIONS").c_str(), po.total_observations));
        if (po.possible_unique_reflections > 0)
            Add(s, KeyReal((prefix + "COMPLETENESS").c_str(),
                           100.0 * po.unique_reflections / po.possible_unique_reflections, "{:.1f}"));
        if (po.unique_reflections > 0) {
            Add(s, KeyReal((prefix + "MULTIPLICITY").c_str(),
                           static_cast<double>(po.total_observations) / po.unique_reflections, "{:.2f}"));
            Add(s, KeyReal((prefix + "I_OVER_SIGMA").c_str(), po.mean_i_over_sigma, "{:.2f}"));
        }
        if (std::isfinite(po.r_meas))
            Add(s, KeyReal((prefix + "R_MEAS").c_str(), po.r_meas, "{:.4f}"));
        if (std::isfinite(po.cc_half))
            Add(s, KeyReal((prefix + "CC_HALF").c_str(), po.cc_half, "{:.4f}"));
    }

    // The three helpers below judge the quoted fit against the shells, so they read the curve the fit was
    // made on: `plain` the standard CC1/2 the shell table prints (cc_half), else the internal weighted one
    // (cc_half_internal). On a sweep without a weak stretch the two are the same number.
    double ShellCC(const MergeStatisticsShell &sh, bool plain) {
        return plain ? sh.cc_half : sh.cc_half_internal;
    }

    // The finest shell whose CC1/2 still reaches the cut's own target: where the table says the signal
    // is, for the completeness quoted beside the written range.
    double FinestSupportedShell(const MergeStatistics &ms, double target, bool plain) {
        double finest = 0.0;
        for (const auto &sh : ms.shells)
            if (std::isfinite(ShellCC(sh, plain)) && ShellCC(sh, plain) >= target && (finest == 0.0 || sh.d_min < finest))
                finest = sh.d_min;
        return finest;   // 0.0 = no shell reaches the target at all
    }

    // The finest resolution the shell table supports a fitted crossing at. A shell's CC1/2 is an
    // average over the shell, so the crossing sits INSIDE the first shell whose average falls below the
    // target, between its d_max and its d_min: a fit anywhere down to that shell's d_min is what the
    // table shows, and only a fit finer than it is one the table refutes. Comparing against the last
    // shell ABOVE the target instead withheld the number on 68 of 100 battery datasets whose fit sat
    // 0.01-0.02 A inside the first sub-target shell. 0.0 when no shell reaches the target; the finest
    // shell when none falls below it.
    double CrossingShellLimit(const MergeStatistics &ms, double target, bool plain) {
        double finest = 0.0;
        for (const auto &sh : ms.shells) {
            if (!std::isfinite(ShellCC(sh, plain)))
                continue;
            if (ShellCC(sh, plain) < target)
                return finest == 0.0 ? 0.0 : sh.d_min;
            finest = sh.d_min;
        }
        return finest;
    }

    // Where CC1/2 climbs back above the cut's target after it has already fallen below it. Below the
    // target a shell carries no signal the cut would keep, so a shell past that point which
    // correlates again is noise correlating with noise: the curve is not a fall-off, and no single
    // resolution can be read off it. Returns that shell's d_min, 0.0 when the curve never climbs
    // back. A wobble that stays ABOVE the target is not this - a fall-off with a noisy shell in it
    // is still a fall-off.
    double CCHalfClimbsBackAboveTarget(const MergeStatistics &ms, double target, bool plain) {
        bool below = false;
        for (const auto &sh : ms.shells) {
            if (!std::isfinite(ShellCC(sh, plain)))
                continue;
            if (ShellCC(sh, plain) < target)
                below = true;
            else if (below)
                return sh.d_min;
        }
        return 0.0;
    }

    // The header block of every report: the version, the build, the input and how the run was invoked.
    ReportSection HeaderSection(const std::string &output_prefix, const std::string &input_file,
                                const RunProvenance &provenance) {
        ReportSection h;
        Add(h, KeyInt("REPORT_VERSION", REPORT_VERSION));
        Add(h, KeyText("RUGNUX_VERSION", jfjoch_version()));
        // The release page of exactly this version; the tag on a release is the version string.
        Add(h, KeyText("RUGNUX_DOWNLOAD",
                       "https://gitea.psi.ch/mx/Jungfraujoch/releases/tag/" + jfjoch_version()));
        // The commit the binary was built from - stamped at BUILD time, not configure time, and a
        // "-dirty" suffix marks uncommitted changes - and the compiler flags it was built with.
        // Both are provenance the version string does not carry: two builds of one commit can
        // differ by flags alone, and -march moves the CPU-bound results.
        if (!jfjoch_git_sha1().empty()) {
            const std::string git_date = jfjoch_git_date();
            Add(h, KeyText("RUGNUX_GIT", git_date.empty() ? jfjoch_git_sha1() : jfjoch_git_sha1() + " " + git_date));
        }
        Add(h, KeyText("BUILD_CXX_FLAGS",
                       jfjoch_build_cxx_flags().empty() ? "NONE" : jfjoch_build_cxx_flags()));
        Add(h, KeyText("DATE", time_UTC(std::chrono::system_clock::now())));
        Add(h, KeyText("INPUT_FILE", input_file));
        Add(h, KeyText("OUTPUT_PREFIX", output_prefix));
        // How the result was produced, what it cost and what it ran on, so the report stands on its
        // own once the shell history it came from is gone. Absent rather than zero where the caller
        // does not know them - the library and the viewer have no command line and no run to time.
        if (!provenance.command_line.empty())
            Add(h, KeyText("COMMAND_LINE", provenance.command_line));
        if (provenance.wall_time_s > 0.0)
            Add(h, KeyReal("WALL_TIME", provenance.wall_time_s, "{:.2f}"));
        if (provenance.gpu_count >= 0) {
            // GPU_COUNT= 0 with no GPU= line is the CPU-only case, and saying so is the point:
            // whether the GPUs were there is the first question about how long the run took.
            Add(h, KeyInt("GPU_COUNT", provenance.gpu_count));
            if (!provenance.gpu_description.empty())
                Add(h, KeyText("GPU", provenance.gpu_description));
        }
        return h;
    }

    // The solvent audit of the refined model (SolventSites.h): REFINE_SOLVENT_ keys. Counts by label as modelled
    // and by the species the surroundings support best; a site disagrees where the best is another species, not
    // ambiguously.
    void AddSolventKeys(ReportSection &s, const std::vector<SolventSite> &sites, const SolventBuildResult &build,
                        const std::string &output_prefix) {
        std::map<std::string, int> labels, best;
        constexpr int LISTED_IONS = 40;   // the rest are in the JSON
        int disagree = 0, ambiguous = 0, ions = 0, ions_disagree = 0;
        std::string ion_rows;
        for (const SolventSite &site : sites) {
            labels[site.label]++;
            best[SolventSpeciesName(site.best)]++;
            ambiguous += site.ambiguous;
            const bool differs = SolventLabelScored(site) && !site.ambiguous && !SolventLabelAgrees(site);
            disagree += differs;
            if (!SolventLabelIsWater(site)) {
                ions++;
                ions_disagree += differs;
                if (ions <= LISTED_IONS)
                    ion_rows += fmt::format("\n  {:<4} {}{:<6} -> {:<3}{} bands {}/{}/{}, {}", site.label, site.chain,
                                            site.seqid, SolventSpeciesName(site.best),
                                            site.ambiguous ? " (ambiguous)" : "", site.n_19_23, site.n_23_26,
                                            site.n_26_32, site.neighbours.empty() ? "no N/O within 3.4 A" : site.neighbours);
            }
        }
        if (ions > LISTED_IONS)
            ion_rows += fmt::format("\n  ... and {} more", ions - LISTED_IONS);
        auto counts = [](const std::map<std::string, int> &m) {
            std::string t;
            for (const auto &[name, n] : m)
                t += fmt::format("{}{} {}", t.empty() ? "" : " ", name, n);
            return t;
        };
        Add(s, KeyEnum("REFINE_SOLVENT", "PERFORMED", {"PERFORMED", "NOT_PERFORMED"}));
        Add(s, KeyInt("REFINE_SOLVENT_SITES", static_cast<int64_t>(sites.size())));
        Add(s, KeyText("REFINE_SOLVENT_LABELS", counts(labels)));
        Add(s, KeyText("REFINE_SOLVENT_BEST", counts(best)));
        Add(s, KeyInt("REFINE_SOLVENT_DISAGREE", disagree));
        Add(s, KeyInt("REFINE_SOLVENT_AMBIGUOUS", ambiguous));
        Add(s, KeyInt("REFINE_SOLVENT_IONS", ions));
        Add(s, KeyInt("REFINE_SOLVENT_IONS_DISAGREE", ions_disagree));
        Add(s, Prose(fmt::format(
                " The waters and ions of the refined model, each scored by its surroundings (an audit: the\n"
                " model is not changed). Per site in {}_solvent.json; the ions, label -> best-supported\n"
                " species, N/O in the bands 1.9-2.3/2.3-2.6/2.6-3.2 A, and their neighbours:{}",
                output_prefix, ion_rows.empty() ? std::string(" none") : ion_rows)));
        if (build.ran) {
            std::string relabelled;
            for (const SolventEdit &e : build.edits)
                if (e.kind == SolventEdit::Kind::Relabelled)
                    relabelled += fmt::format("\n  {} -> {}: {}", e.site, e.species, e.reason);
            Add(s, KeyInt("REFINE_SOLVENT_ADDED", build.added));
            Add(s, KeyInt("REFINE_SOLVENT_REMOVED", build.removed));
            Add(s, KeyInt("REFINE_SOLVENT_RELABELLED", build.relabelled));
            Add(s, KeyInt("REFINE_SOLVENT_NOT_SOLVENT", build.not_solvent));
            Add(s, KeyInt("REFINE_SOLVENT_BUILD_ROUNDS", build.rounds));
            Add(s, KeyReal("REFINE_SOLVENT_BUILD_SECONDS", build.seconds, "{:.1f}", true));
            Add(s, Prose(fmt::format(
                    " Waters were added at difference-map peaks with a hydrogen-bond partner and removed where the\n"
                    " maps no longer hold them, and waters and ions relabelled where their surroundings and density\n"
                    " support another species, each round kept only where refining its solvent lowered R-free: {}\n"
                    " added, {} of the model's taken out, {} relabelled, in {} round{} ({}). {} peaks are not solvent\n"
                    " (bonded to the model, beside a displaced atom, a truncated side chain, a molecule's or elongated\n"
                    " density, denser than S and P): reported, not filled. Each, with its reason, in\n"
                    " {}_solvent.json.{}",
                    build.added, build.removed, build.relabelled, build.rounds, build.rounds == 1 ? "" : "s",
                    build.stop, build.not_solvent, output_prefix,
                    relabelled.empty() ? std::string() : " The relabelled sites, new species and old, by score:" + relabelled)));
        }
    }

    // The SUMMARY's Anomalous row, its verdict first; empty where the merge has no anomalous split.
    // Electrons scatter with no anomalous term, and dynamical scattering breaks Friedel's law the way an
    // anomalous scatterer would: on electron data the row says so and gives no verdict.
    std::string AnomalousRow(const ProcessResult &result, bool electrons) {
        const auto &o = result.merge_statistics.overall;
        if (!std::isfinite(o.cc_anom) && !std::isfinite(o.abs_diff_over_sigma_anomalous))
            return "";
        if (electrons)
            return "not applicable: electrons scatter with no anomalous term, and the differences between "
                   "Friedel mates measured here are dynamical scattering";
        // The lowest shell's CC_anom: the anomalous signal lives where I/sigma is highest, and
        // the overall value averages it away with the outer shells' noise.
        double cc_anom_low = NAN;
        int cc_anom_low_pairs = 0;
        for (const auto &sh : result.merge_statistics.shells)
            if (std::isfinite(sh.cc_anom)) {
                cc_anom_low = sh.cc_anom;
                cc_anom_low_pairs = sh.cc_anom_pairs;
                break;
            }
        std::string stats;
        if (std::isfinite(cc_anom_low))
            stats = fmt::format("CC_anom {:.2f} over {} pairs in the lowest shell, {:.2f} over all {} pairs",
                                cc_anom_low, cc_anom_low_pairs, o.cc_anom, o.cc_anom_pairs);
        if (std::isfinite(o.anomalous_measurability))
            stats += fmt::format("{}measurability {:.2f}", stats.empty() ? "" : ", ", o.anomalous_measurability);
        // With a placed model the anomalous difference map at it decides, in both directions:
        // it pools every Bijvoet pair coherently, so it reads a signal the per-reflection
        // statistics cannot, and it reads nothing where a systematic Friedel difference gave
        // them a value. Its strongest reading: the mean over the scatterers (many weak sulfurs),
        // the highest site at any atom (a water that is an ion), or a peak off the model.
        // A model that was tried and rejected has a map too, but it is the negative result:
        // the row reads as a run without the model writes it.
        const auto *mv = result.model_validation ? &*result.model_validation : nullptr;
        const char *verdict;
        if (mv && result.ModelPlaced() && mv->anomalous_scatterers > 0) {
            double peak = -INFINITY;
            std::string at;
            for (const auto &site : mv->anomalous_sites)
                if (site.sigma > peak) { peak = site.sigma; at = site.label; }
            for (const auto &p : mv->anomalous_unexplained)
                if (p.sigma > peak) { peak = p.sigma; at = fmt::format("a peak {:.1f} A from {}", p.nearest_atom_distance, p.nearest_atom); }
            const double mean = mv->anomalous_scatterer_mean_sigma;
            verdict = mean >= ANOM_MAP_MEAN_SIGNAL || peak >= ANOM_MAP_PEAK_SIGNAL ? "signal present"
                    : mean >= ANOM_MAP_MEAN_WEAK || peak >= ANOM_MAP_PEAK_WEAK ? "weak signal"
                    : "no usable signal";
            return fmt::format("{}: the sigma-weighted model-phased anomalous map reads {:.1f} sigma over the "
                               "model's {} anomalous scatterers, {:.1f} at most ({}); {}",
                               verdict, mean, mv->anomalous_scatterers, peak, at, stats);
        } else {
            // Without a map only the data's own CC_anom speaks, and below the threshold it cannot rule out a
            // signal that a model-phased map would still show (a single metal over many weak differences).
            // The CC of n pairs without signal scatters by about 1/sqrt(n) (two pairs always read +1 or -1), so
            // it has to clear twice that as well.
            const double threshold = std::max(ANOM_CC_SIGNAL, 2.0 / std::sqrt(cc_anom_low_pairs));
            verdict = !std::isfinite(cc_anom_low) ? "not determined, too few Bijvoet pairs"
                    : cc_anom_low >= threshold ? "signal present"
                    : "not detected from the data alone";
            return fmt::format("{} ({}; no model to read an anomalous map at)", verdict, stats);
        }
    }

    // The refinement's keys (Refinement.h): REFINE_ of the refinement of a placed model and of --mode refine, with every term of the
    // score of the refined model under REFINE_SCORE_. anomalous_signal: the SUMMARY's Anomalous row says the data
    // carry usable anomalous signal, so the blobs list the anomalous map's peak at each; without it that is noise.
    void AddRefinementKeys(ReportSection &s, const RefinementResult &rf, const std::string &output_prefix,
                           bool anomalous_signal) {
        Add(s, Blank());
        if (!rf.ok) {
            Add(s, KeyEnum("REFINE", "NOT_PERFORMED", {"PERFORMED", "NOT_PERFORMED"}));
            Add(s, KeyText("REFINE_REASON", rf.failure_reason));
        } else {
            Add(s, KeyEnum("REFINE", "PERFORMED", {"PERFORMED", "NOT_PERFORMED"}));
            Add(s, KeyText("REFINE_DEVICE", rf.on_gpu ? "GPU" : "CPU", true));
            Add(s, KeyReal("REFINE_SECONDS", rf.seconds, "{:.1f}", true));
            Add(s, KeyReal("REFINE_D_MIN", rf.d_min, "{:.2f}"));
            Add(s, KeyText("REFINE_ADP_INPUT", rf.adp_input));
            Add(s, KeyReal("REFINE_R_WORK_START", rf.r_work_start, "{:.4f}"));
            Add(s, KeyReal("REFINE_R_FREE_START", rf.r_free_start, "{:.4f}"));
            Add(s, KeyInt("REFINE_RIGID_BODIES", rf.rigid_bodies));
            Add(s, KeyReal("REFINE_R_WORK_PLACEMENT", rf.r_work_placement, "{:.4f}"));
            Add(s, KeyReal("REFINE_R_FREE_PLACEMENT", rf.r_free_placement, "{:.4f}"));
            if (rf.restrained) {
                Add(s, KeyReal("REFINE_R_WORK", rf.r_work, "{:.4f}"));
                Add(s, KeyReal("REFINE_R_FREE", rf.r_free, "{:.4f}"));
                Add(s, KeyBool("REFINE_AS_GIVEN", rf.as_given));
                Add(s, KeyReal("REFINE_RMSD_BONDS", rf.geometry.rmsd_bonds, "{:.4f}"));
                if (rf.geometry.metal_bonds > 0)
                    Add(s, KeyReal("REFINE_RMSD_METAL_BONDS", rf.geometry.rmsd_metal, "{:.4f}"));
                Add(s, KeyReal("REFINE_RMSD_ANGLES", rf.geometry.rmsd_angles, "{:.2f}"));
                Add(s, KeyReal("REFINE_RMSD_BONDS_START", rf.geometry_start.rmsd_bonds, "{:.4f}", true));
                Add(s, KeyReal("REFINE_RMSD_ANGLES_START", rf.geometry_start.rmsd_angles, "{:.2f}", true));
                Add(s, KeyInt("REFINE_CLASHES", rf.geometry.clashes));
                Add(s, KeyInt("REFINE_SIDE_CHAINS_TURNED", rf.side_chains_turned));
                Add(s, KeyInt("REFINE_SIDE_CHAIN_FIELD_MOVED", rf.side_chain_field_moved));
                Add(s, KeyInt("REFINE_SIDE_CHAIN_FIELD_PRUNED", rf.side_chain_field_pruned));
                Add(s, KeyReal("REFINE_XRAY_WEIGHT", rf.weight, "{:.4g}", true));
                if (rf.ncs_groups > 0) {
                    Add(s, KeyInt("REFINE_NCS_GROUPS", rf.ncs_groups));
                    Add(s, KeyInt("REFINE_NCS_COPIES", rf.ncs_copies));
                    Add(s, KeyText("REFINE_NCS_CHAINS", rf.ncs_chains));
                    Add(s, KeyInt("REFINE_NCS_RESTRAINTS", rf.ncs_restraints, true));
                    Add(s, KeyReal("REFINE_NCS_SIGMA", rf.ncs_sigma, "{:.3g}"));
                    Add(s, KeyReal("REFINE_NCS_RMSD_START", rf.ncs_rmsd_start, "{:.3f}"));
                    Add(s, KeyReal("REFINE_NCS_RMSD", rf.ncs_rmsd, "{:.3f}"));
                    Add(s, KeyInt("REFINE_NCS_RELEASED", rf.ncs_released));
                }
                Add(s, KeyText("REFINE_ADP_MODEL", rf.adp_model));
                Add(s, KeyInt("REFINE_ANISO_ATOMS", rf.aniso_atoms));
                Add(s, KeyInt("REFINE_TLS_GROUPS", rf.tls_groups));
                Add(s, KeyInt("REFINE_ATOMS", rf.atoms));
                Add(s, KeyInt("REFINE_ATOMS_REFINED", rf.refined_atoms));
                Add(s, KeyInt("REFINE_RESIDUES_FIXED", rf.fixed_residues));
                if (!rf.fixed_names.empty()) {
                    std::string names;
                    for (const std::string &n : rf.fixed_names)
                        names += (names.empty() ? "" : " ") + n;
                    Add(s, KeyText("REFINE_RESIDUES_FIXED_NAMES", names));
                }
            }
            Add(s, KeyReal("REFINE_BULK_SOLVENT_K_SOL", rf.k_sol, "{:.3f}", true));
            Add(s, KeyReal("REFINE_BULK_SOLVENT_B_SOL", rf.b_sol, "{:.1f}", true));
            // The twin hypothesis (RefinementResult::twin_decision): TWINNED where the model and every REFINE_ key
            // above are of the refinement against the twinned data.
            Add(s, KeyEnum("REFINE_TWIN", rf.twin_decision.empty() ? "NOT_TESTED" : rf.twin_decision,
                           {"NOT_TESTED", "NO_TWIN_LAW", "FREE_SET_SPLIT", "ZERO_FRACTION", "UNTWINNED", "TWINNED"}));
            if (!rf.twin_law.empty())
                Add(s, KeyText("REFINE_TWIN_LAW", rf.twin_law));
            if (rf.twin_split_pairs > 0)
                Add(s, KeyInt("REFINE_TWIN_SPLIT_PAIRS", rf.twin_split_pairs));
            if (std::isfinite(rf.twin_r_free)) {
                Add(s, KeyReal("REFINE_TWIN_FRACTION", rf.twin_fraction, "{:.3f}"));
                Add(s, KeyReal("REFINE_TWIN_R_WORK", rf.twin_r_work, "{:.4f}"));
                Add(s, KeyReal("REFINE_TWIN_R_FREE", rf.twin_r_free, "{:.4f}"));
                Add(s, KeyReal("REFINE_TWIN_R_FREE_NULL", rf.twin_r_free_null, "{:.4f}"));
                Add(s, KeyReal("REFINE_TWIN_FRACTION_NULL", rf.twin_fraction_null, "{:.3f}", true));
                Add(s, KeyReal("REFINE_TWIN_NULL_Z", rf.twin_null_z, "{:.1f}"));
                if (!rf.twin_rule.empty())
                    Add(s, KeyEnum("REFINE_TWIN_RULE", rf.twin_rule, {"NULL", "NULL+LTEST"}));
                Add(s, KeyReal("REFINE_UNTWINNED_R_WORK", rf.untwinned_r_work, "{:.4f}"));
                Add(s, KeyReal("REFINE_UNTWINNED_R_FREE", rf.untwinned_r_free, "{:.4f}"));
            }
            if (rf.twin_free_closed > 0)
                Add(s, KeyInt("REFINE_TWIN_FREE_CLOSED", rf.twin_free_closed));
            if (!rf.twin_multi_decision.empty()) {
                Add(s, KeyEnum("REFINE_TWIN_MULTI", rf.twin_multi_decision, {"MULTI_UNTWINNED", "MULTI_TWINNED"}));
                Add(s, KeyText("REFINE_TWIN_MULTI_DOMAINS", rf.twin_multi_domains));
                if (std::isfinite(rf.twin_multi_r_free)) {   // not where every added domain fell below the bar
                    Add(s, KeyReal("REFINE_TWIN_MULTI_R_WORK", rf.twin_multi_r_work, "{:.4f}"));
                    Add(s, KeyReal("REFINE_TWIN_MULTI_R_FREE", rf.twin_multi_r_free, "{:.4f}"));
                    Add(s, KeyReal("REFINE_TWIN_MULTI_R_FREE_NULL", rf.twin_multi_r_free_null, "{:.4f}"));
                    Add(s, KeyReal("REFINE_TWIN_MULTI_NULL_Z", rf.twin_multi_null_z, "{:.1f}"));
                }
            }
            int kinds[5] = {0, 0, 0, 0, 0};
            for (const DensityBlob &b : rf.blobs)
                kinds[static_cast<int>(b.kind)]++;
            Add(s, KeyInt("REFINE_BLOBS", static_cast<int64_t>(rf.blobs.size())));
            Add(s, KeyInt("REFINE_BLOBS_LIGAND", kinds[static_cast<int>(DensityBlob::Kind::Ligand)]));
            Add(s, KeyInt("REFINE_BLOBS_WATER", kinds[static_cast<int>(DensityBlob::Kind::Water)]));
            Add(s, KeyInt("REFINE_BLOBS_ION", kinds[static_cast<int>(DensityBlob::Kind::Ion)]));
            Add(s, KeyInt("REFINE_BLOBS_MODEL_ERROR", kinds[static_cast<int>(DensityBlob::Kind::ModelError)]));
            std::string top;
            for (size_t i = 0; i < std::min<size_t>(rf.blobs.size(), 5); i++) {
                const DensityBlob &b = rf.blobs[i];
                top += fmt::format("\n  {:<11} peak {:5.1f} sigma, {:6.1f} A^3, at {:7.2f} {:7.2f} {:7.2f}, {:.1f} A from {}",
                                   DensityBlobKindName(b.kind), b.peak_sigma, b.volume, b.centroid.x, b.centroid.y,
                                   b.centroid.z, b.nearest_atom_distance, b.nearest_atom);
                if (anomalous_signal && std::isfinite(b.anomalous_sigma))
                    top += fmt::format(", anomalous peak {:.1f} sigma", b.anomalous_sigma);
            }
            Add(s, Prose(fmt::format(
                    " The placed model was refined against these data: each chain as a rigid body and\n"
                    " one B per residue, then every atom restrained by the dictionary carried in rugnux, the\n"
                    " X-ray weight chosen by R-free with the geometry held within bounds. REFINE_ keys describe\n"
                    " the refined model, which is written as {}_refined_model.cif with its maps; R_WORK and\n"
                    " R_FREE above remain the model as given. The refinement decided nothing about the\n"
                    " processing. The strongest unexplained blobs of its difference map ({}_blobs.json):{}",
                    output_prefix, output_prefix, top.empty() ? std::string(" none") : top)));
            if (rf.solvent)
                AddSolventKeys(s, *rf.solvent, rf.solvent_build, output_prefix);
            else
                Add(s, KeyEnum("REFINE_SOLVENT", "NOT_PERFORMED", {"PERFORMED", "NOT_PERFORMED"}));
        }
        if (rf.ok) {
            // the model the refinement ended with, as REFINE_R_WORK/REFINE_R_FREE (the model as given where it was
            // only scored: REFINE_R_WORK_START and REFINE_RMSD_BONDS_START say where it began)
            const RefinementScore &sc = rf.score;
            const GeometryStatistics &geometry = rf.restrained ? rf.geometry : rf.geometry_start;
            Add(s, KeyReal("REFINE_SCORE_R_WORK", sc.r_work, "{:.4f}"));
            Add(s, KeyReal("REFINE_SCORE_R_FREE", sc.r_free, "{:.4f}"));
            Add(s, KeyInt("REFINE_SCORE_N_WORK", sc.n_work));
            Add(s, KeyInt("REFINE_SCORE_N_FREE", sc.n_free));
            Add(s, KeyReal("REFINE_SCORE_K_OVERALL", sc.k_overall, "{:.5g}", true));
            Add(s, KeyReal("REFINE_SCORE_B_ISO", sc.b_iso, "{:.2f}", true));
            Add(s, KeyText("REFINE_SCORE_B_ANISO", fmt::format("{:.2f} {:.2f} {:.2f} {:.2f} {:.2f} {:.2f}", sc.b_aniso[0],
                                                              sc.b_aniso[1], sc.b_aniso[2], sc.b_aniso[3], sc.b_aniso[4],
                                                              sc.b_aniso[5]), true));
            Add(s, KeyReal("REFINE_SCORE_K_SOL", sc.k_sol, "{:.4f}", true));
            Add(s, KeyReal("REFINE_SCORE_B_SOL", sc.b_sol, "{:.2f}", true));
            Add(s, KeyReal("REFINE_SCORE_MASK_SPACING", sc.mask_spacing, "{:.3f}", true));
            Add(s, KeyInt("REFINE_SCORE_HYDROGENS", sc.hydrogens, true));
            Add(s, KeyReal("REFINE_SCORE_NLL_WORK", sc.nll_work, "{:.1f}", true));
            Add(s, KeyReal("REFINE_SCORE_NLL_FREE", sc.nll_free, "{:.1f}", true));
            Add(s, KeyReal("REFINE_SCORE_FOM", sc.fom, "{:.4f}", true));
            Add(s, KeyReal("REFINE_SCORE_RMSD_BONDS", geometry.rmsd_bonds, "{:.4f}", true));
            Add(s, KeyReal("REFINE_SCORE_RMSZ_BONDS", geometry.rmsz_bonds, "{:.3f}", true));
            Add(s, KeyReal("REFINE_SCORE_RMSD_METAL_BONDS", geometry.rmsd_metal, "{:.4f}", true));
            Add(s, KeyReal("REFINE_SCORE_RMSD_BONDS_ALL", geometry.RmsdAllBonds(), "{:.4f}", true));
            Add(s, KeyReal("REFINE_SCORE_RMSD_ANGLES", geometry.rmsd_angles, "{:.3f}", true));
            Add(s, KeyReal("REFINE_SCORE_RMSZ_ANGLES", geometry.rmsz_angles, "{:.3f}", true));
            if (!sc.shells.empty()) {
                ReportEntry e;
                e.kind = ReportEntry::Kind::Table;
                e.developer_only = true;
                e.table.columns = {"D_MAX", "D_MIN", "N_WORK", "N_FREE", "R_WORK", "R_FREE"};
                e.table.text_header = "   D_MAX   D_MIN  N_WORK  N_FREE  R_WORK  R_FREE";
                for (const RefinementShell &sh : sc.shells) {
                    e.table.text_rows.push_back(fmt::format("{:8.2f}{:8.2f}{:8d}{:8d}{:8.4f}{:8.4f}", sh.d_max, sh.d_min,
                                                            sh.n_work, sh.n_free, sh.r_work, sh.r_free));
                    std::vector<ReportValue> row;
                    for (double v : {sh.d_max, sh.d_min, double(sh.n_work), double(sh.n_free), sh.r_work, sh.r_free}) {
                        ReportValue rv;
                        rv.type = ReportValue::Type::Real;
                        rv.real = v;
                        rv.text = fmt::format("{}", v);
                        row.push_back(rv);
                    }
                    e.table.cells.push_back(std::move(row));
                }
                Add(s, std::move(e));
            }
        }
    }
}

// One verdict, in the words every other place uses (TwinningVerdictLine): INDICATED is a twin in a class that
// admits one; SYMMETRY_SUSPECT is the same low reading in a holohedral class, where it says an adopted operator
// averages unequal intensities. NOT_READABLE where <|L|> reads outside the range any twin fraction gives: then
// neither twinning nor a false operator is read from it. NO_TWIN_LAW: twin-like, but the lattice admits no twin law
// for the group (see TwinningAnalysisResult::twin_like_without_twin_law) - a question about the symmetry.
std::string TwinningVerdictKey(const ProcessResult &r) {
    const auto &tw = r.twinning;
    // Statistics that were read, but on too few pairs and reflections to mean anything.
    const bool too_few = (tw.l_test_pairs > 0 || tw.moment_reflections > 0)
                         && tw.l_test_pairs < MIN_TWIN_STATISTIC_PAIRS && tw.moment_reflections < MIN_TWIN_STATISTIC_PAIRS;
    return TwinStatisticsAbnormal(r) || too_few ? "NOT_READABLE"
           : tw.adopted_operators_suspect   ? "SYMMETRY_SUSPECT"
           : tw.twinning_suspected          ? "INDICATED"
           : tw.twin_like_without_twin_law  ? "NO_TWIN_LAW"
                                            : "NO_INDICATION";
}

// ---------------------------------------------------------------------------- the emitter
// Populates the document. Nothing here writes to a stream: the order of the FILE is the renderer's
// business, which is what lets the SUMMARY sit above the sections whose warnings it reports.
ReportDocument BuildReportDocument(const std::string &output_prefix,
                                   const std::string &input_file,
                                   const DiffractionExperiment &experiment,
                                   const ProcessResult &result,
                                   const RunProvenance &provenance) {
    ReportDocument doc;
    const bool rotation = experiment.IsRotationIndexing();
    const bool merged = result.has_merge_statistics;
    doc.warnings = result.warnings;
    // SUMMARY rows filled by the sections that measure them; empty leaves the row out.
    std::string beam_centre_row, overload_row, overlap_row;

    // ------------------------------------------------------------------ header block
    doc.sections.push_back(HeaderSection(output_prefix, input_file, provenance));

    // ------------------------------------------------- 1. DATA SET AND GEOMETRY
    {
        ReportSection s;
        s.title = "1. DATA SET AND GEOMETRY";
        Add(s, KeyEnum("EXPERIMENT_TYPE", rotation ? "ROTATION" : "STILLS", {"ROTATION", "STILLS"}));
        Add(s, KeyInt("IMAGES_PROCESSED", static_cast<int64_t>(result.images_processed)));
        Add(s, KeyInt("IMAGES_MISSING", static_cast<int64_t>(result.images_missing)));
        Add(s, KeyInt("IMAGES_UNREADABLE", static_cast<int64_t>(result.images_unreadable)));
        // --mode scale of several _process.h5 files: images, indexed, merged and left-out crystals, file.
        for (size_t i = 0; i < result.scale_inputs.size(); ++i) {
            const auto &in = result.scale_inputs[i];
            Add(s, KeyText(fmt::format("INPUT_{:02}", i + 1).c_str(),
                           fmt::format("{} {} {} {} {}", in.images, in.indexed, in.merged, in.indexed - in.merged,
                                       in.file)));
        }
        // Several inputs read as one stills run: images, indexed, file - k as the _plot.txt dataset column counts.
        for (size_t i = 0; i < result.dataset_inputs.size(); ++i) {
            const auto &in = result.dataset_inputs[i];
            Add(s, KeyText(fmt::format("DATASET_{:02}", i + 1).c_str(),
                           fmt::format("{} {} {}", in.images, in.indexed, in.file)));
        }
        Add(s, KeyReal("WAVELENGTH", experiment.GetWavelength_A(), "{:.5f}"));
        if (const auto gonio = experiment.GetGoniometer()) {
            // The oscillation the run integrated at: the file's, scaled where the run adopted a
            // goniometer rotation scale (the starting angle is the stage's, and stays).
            const double scale = result.post_refine && result.post_refine->rotation_scale_suspect
                                 ? result.post_refine->rotation_scale : 1.0;
            Add(s, KeyReal("OSCILLATION_RANGE", gonio->GetIncrement_deg() * scale, "{:.4f}"));
            Add(s, KeyReal("STARTING_ANGLE", gonio->GetStart_deg(), "{:.3f}"));
            // The axis the run integrated and merged at: the file's, turned where the run found it the other way
            // round, and refined.
            const auto ax = result.used_rotation_axis.value_or(gonio->GetAxis());
            Add(s, KeyText("ROTATION_AXIS", fmt::format("{:.6f} {:.6f} {:.6f}", ax.x + 0.0f, ax.y + 0.0f, ax.z + 0.0f)));
        }
        Add(s, KeyReal("DETECTOR_DISTANCE", result.used_distance_mm, "{:.3f}"));
        Add(s, KeyText("BEAM_CENTRE", fmt::format("{:.2f} {:.2f}", result.used_beam_x_pxl,
                                                  result.used_beam_y_pxl)));
        Add(s, KeyText("DETECTOR_TILT", fmt::format("{:.4f} {:.4f} {:.4f}",
                                                    result.used_detector_tilt_deg[0],
                                                    result.used_detector_tilt_deg[1],
                                                    result.used_detector_tilt_deg[2])));
        Add(s, KeyText("DIRECT_BEAM", fmt::format("{:.2f} {:.2f}", result.used_direct_beam_x_pxl,
                                                  result.used_direct_beam_y_pxl)));
        if (result.refined_detector_tilt_deg)
            Add(s, KeyText("REFINED_DETECTOR_TILT",
                           fmt::format("{:.4f} {:.4f}", (*result.refined_detector_tilt_deg)[0],
                                       (*result.refined_detector_tilt_deg)[1])));
        if (result.refused_detector_tilt_deg)
            Add(s, KeyText("REFUSED_DETECTOR_TILT",
                           fmt::format("{:.4f} {:.4f}", (*result.refused_detector_tilt_deg)[0],
                                       (*result.refused_detector_tilt_deg)[1])));

        // What the beam flew through, and what assuming it was worth. NOTHING in any file rugnux
        // reads states the medium, so this is an ASSUMPTION the run made on the user's behalf and
        // the report is the only place it becomes visible. Its worth is quoted as the shift it puts
        // into the Wilson B, because on an untilted detector the correction is a pure function of
        // resolution: it cancels within a resolution shell, so a change of Wilson-plot slope is its
        // whole effect on merged data, and it is the number a user would otherwise be puzzled by.
        {
            const auto medium = experiment.GetBraggIntegrationSettings().GetFlightPath();
            const auto fp = sensor_absorption::FlightPathAttenuation::Build(
                    medium, result.used_distance_mm, experiment.GetWavelength_A());
            // Over the range the Wilson B is actually fitted on: from as far as the detector
            // reaches in to the 4 A convention CalcGlobalWilsonB uses, since below that the Wilson
            // plot is not a line. Quoting it over the whole detector instead would average the
            // slope against a low-resolution stretch where the correction is flat and understate it.
            const double dB = fp.WilsonBShift_A2(experiment.GetDetectorMaxResolution_A(), 4.0,
                                                 experiment.GetWavelength_A());
            Add(s, KeyEnum("FLIGHT_PATH", medium == FlightPathMedium::Air ? "AIR"
                                          : (medium == FlightPathMedium::Helium ? "HELIUM" : "VACUUM"),
                           {"AIR", "HELIUM", "VACUUM"}));
            Add(s, KeyReal("FLIGHT_PATH_WILSON_B", dB, "{:.2f}"));
            // Worth a warning only where it is worth something: below a couple of A^2 the assumption
            // cannot be read off the merged data at all, and every hard-X-ray geometry in use is far
            // under that. This gates a SENTENCE, never a number - the correction itself is applied
            // the same way whatever this says.
            if (medium == FlightPathMedium::Air && std::fabs(dB) >= 2.0)
                Warn(doc, PathologyCode::FLIGHT_PATH, fmt::format(
                        "an AIR flight path was assumed, which is worth {:.1f} A^2 of Wilson B here; "
                        "no file states the medium, so a station with a helium cone or an evacuated "
                        "flight tube needs a re-run with --flight-path helium (or vacuum)", dB));
        }

        // The same geometry once more as the object jfjoch_broker takes it in - the four required
        // properties of dataset_settings in broker/jfjoch_api.yaml, spelled the way the API spells
        // them. One line, valid JSON, so a script can lift it with a grep and POST it back.
        {
            constexpr double RAD = PI / 180.0;
            const auto &t = result.used_detector_tilt_deg;
            std::string rot;
            // The rotations belong here whenever they are not zero: a block that omits them describes
            // a FLAT detector, which is a different geometry from the one this run used.
            if (t[0] != 0.0 || t[1] != 0.0 || t[2] != 0.0)
                rot = fmt::format(R"(, "poni_rot1_rad": {:.6f}, "poni_rot2_rad": {:.6f}, )"
                                  R"("poni_rot3_rad": {:.6f})",
                                  t[0] * RAD, t[1] * RAD, t[2] * RAD);
            Add(s, KeyText("JFJOCH_DATASET_SETTINGS",
                           fmt::format(R"({{"beam_x_pxl": {:.2f}, "beam_y_pxl": {:.2f}, )"
                                       R"("detector_distance_mm": {:.3f}, "incident_energy_keV": {:.4f}{}}})",
                                       result.used_beam_x_pxl, result.used_beam_y_pxl,
                                       result.used_distance_mm,
                                       experiment.GetDatasetSettings().GetPhotonEnergy_keV(), rot)));
        }
        if (result.spot_resolution_estimate_A.has_value())
            Add(s, KeyReal("SPOT_RESOLUTION_ESTIMATE", *result.spot_resolution_estimate_A, "{:.2f}"));
        if (result.spot_false_pixels_loosened.has_value())
            Add(s, KeyReal("SPOT_FALSE_PIXELS_LOOSENED", *result.spot_false_pixels_loosened, "{:.0f}"));
        if (result.pass_count > 1) {
            Add(s, KeyText("PASS", fmt::format("{} of {}", result.pass_number, result.pass_count)));
            Add(s, KeyText("PASS_DECISION", result.pass_decision, true));
            if (result.geometry_not_converged)
                Warn(doc, PathologyCode::GEOMETRY_NOT_CONVERGED,
                     "the detector geometry post-refinement was still moving when the run stopped walking "
                     "it: every round lowered the held-out residual, so the geometry this result was "
                     "integrated at is the best one reached, not a settled one (see PASS_DECISION)");
        }

        // The beam centre against the file's. The file's is read off the experiment the run was
        // given - the header, with the header's tilt - and compared with where the result was
        // integrated (the refined geometry) and with where the scattered background put the beam. The
        // run corrects a wrong centre for itself; every other program reading the same file does not,
        // which is why this is worth a warning however well the run went. The tolerance is the one the
        // pre-scan's check prints (BeamCenterNeed_pxl), taken on the run's own cell.
        {
            const auto file_direct = experiment.GetDiffractionGeometry().GetDirectBeam_pxl();
            const double pixel_mm = experiment.GetPixelSize_mm();
            const double need = result.beam_centre_need_pxl;
            const double moved = std::hypot(result.used_direct_beam_x_pxl - file_direct.first,
                                            result.used_direct_beam_y_pxl - file_direct.second);
            const auto &bg = result.background_beam_centre;
            const double bg_moved = bg ? std::hypot(bg->beam_x_pxl - file_direct.first,
                                                    bg->beam_y_pxl - file_direct.second) : NAN;
            Add(s, KeyText("FILE_DIRECT_BEAM", fmt::format("{:.2f} {:.2f}", file_direct.first,
                                                           file_direct.second)));
            if (bg)
                Add(s, KeyText("BACKGROUND_DIRECT_BEAM", fmt::format("{:.2f} {:.2f} {:.2f}", bg->beam_x_pxl,
                                                                     bg->beam_y_pxl, bg->sigma_pxl)));
            Add(s, KeyReal("BEAM_CENTRE_SHIFT", moved, "{:.2f}"));
            if (std::isfinite(need))
                Add(s, KeyReal("BEAM_CENTRE_TOLERANCE", need, "{:.2f}"));
            // The refined geometry is the evidence wherever the run refined one: the background fit can
            // be pulled by an asymmetric background, and where both exist and disagree the spot
            // positions are what the result rests on. Only a run that refined nothing - no rotation
            // post-refinement, no stills geometry fit on the sample - is warned on the background alone,
            // and only where the fit resolves the difference at all (three of its own sigma, as the
            // pre-scan's check reads it).
            const bool refined_centre = result.post_refine.has_value() || result.stills_geometry_frames > 0;
            const bool bg_resolves = bg && bg_moved > 3.0 * bg->sigma_pxl;
            const std::string bg_text = bg ? fmt::format("the scattered background at ({:.2f}, {:.2f}) +- {:.2f} px",
                                                         bg->beam_x_pxl, bg->beam_y_pxl, bg->sigma_pxl)
                                           : std::string();
            const double warn_at = BEAM_CENTRE_WARNING_NEEDS * need;
            if (std::isfinite(need) && moved > warn_at) {
                beam_centre_row = fmt::format("the file's is OFF by {:.1f} px ({:.2f} mm) - correct the "
                                              "beamline value", moved, moved * pixel_mm);
                Warn(doc, PathologyCode::BEAM_CENTRE_OFF, fmt::format(
                        "the beam centre in the input file is {:.1f} px ({:.2f} mm) from where this run found "
                        "the direct beam, more than three times the {:.1f} px this geometry needs it to be right "
                        "to: the file puts the direct beam at ({:.2f}, {:.2f}), the refined geometry at ({:.2f}, "
                        "{:.2f}){}. This run used the refined centre, but any other program given this file "
                        "starts from the wrong one - correct the beam centre at the beamline (or in the "
                        "file's header) to ({:.2f}, {:.2f})",
                        moved, moved * pixel_mm, need, file_direct.first, file_direct.second,
                        result.used_direct_beam_x_pxl, result.used_direct_beam_y_pxl,
                        bg ? ", " + bg_text : std::string(),
                        result.used_direct_beam_x_pxl, result.used_direct_beam_y_pxl));
            } else if (std::isfinite(need) && !refined_centre && bg_resolves && bg_moved > warn_at) {
                beam_centre_row = fmt::format("the background puts it {:.1f} px ({:.2f} mm) from the file's - "
                                              "check the beamline value", bg_moved, bg_moved * pixel_mm);
                Warn(doc, PathologyCode::BEAM_CENTRE_OFF, fmt::format(
                        "the beam centre in the input file may be off: the file puts the direct beam at "
                        "({:.2f}, {:.2f}), {} - {:.1f} px ({:.2f} mm) away, more than three times the {:.1f} px "
                        "this geometry needs the centre to be right to. Nothing on this run refined the centre, so "
                        "this is the background's word alone: check the beam centre at the beamline and "
                        "correct it if this is confirmed",
                        file_direct.first, file_direct.second, bg_text, bg_moved, bg_moved * pixel_mm, need));
            } else if (std::isfinite(need) && moved > need)
                beam_centre_row = fmt::format("the file's is {:.1f} px ({:.2f} mm) from the refined one, more than "
                                              "the {:.1f} px this geometry needs but under three times it - worth "
                                              "correcting at the beamline", moved, moved * pixel_mm, need);
            else if (std::isfinite(need))
                beam_centre_row = fmt::format("the file's is within the {:.1f} px this geometry needs ({:.1f} px "
                                              "from the refined one)", need, moved);
        }

        Add(s, Blank());
        // Where the geometry came from. This is the whole provenance story a user needs, because a
        // user acts on exactly one geometry: the one the result was produced with.
        Add(s, Prose(fmt::format(
                " This is the geometry the result was integrated at{}. BEAM_CENTRE is the PONI - the\n"
                " foot of the perpendicular from the sample - and DIRECT_BEAM is where the beam actually\n"
                " lands; on a tilted detector they are different points. DETECTOR_TILT is rot1/rot2/rot3\n"
                " in degrees. JFJOCH_DATASET_SETTINGS is the same geometry as jfjoch_broker takes it,\n"
                " ready to POST back for the next collection.",
                result.pass_count > 1 ? ", which on a rotation run is the post-refined\n"
                                        " geometry rather than the values in the input file"
                                      : "")));
        if (result.spot_resolution_estimate_A.has_value())
            Add(s, Prose(" SPOT_RESOLUTION_ESTIMATE is how far the data were expected to reach, read off the\n"
                         " found spots alone - a prediction to about 0.2 A, not what the run achieved."));

        // The long-form geometry material: correct, and none of it changes what a user does next.
        if (result.refined_detector_tilt_deg)
            Add(s, Prose(" REFINED_DETECTOR_TILT is rot1/rot2 in degrees as THIS pass's rotation indexing fitted\n"
                         " them, and is not what this pass integrated at: on a two-pass run the tilt above is the\n"
                         " FIRST pass's fit, and this is the second pass re-fitting it on its own better geometry.\n"
                         " Where the two agree the fit has settled; where they do not, that component is still\n"
                         " travelling and neither number is the end of it.\n"
                         " How much one sweep determines depends on how far its 2theta reaches. The tilt moves the\n"
                         " direct beam exactly as the beam centre does, so at small 2theta what a sweep determines\n"
                         " is the DIRECT_BEAM above and not the split between the two; what survives that alias\n"
                         " grows as the square of the scattering angle, and on a short-distance long-wavelength\n"
                         " sweep it is large enough that the fit reproduces a separately measured tilt to a few\n"
                         " hundredths of a degree. Where 2theta is ordinary, the MEDIAN of this value over\n"
                         " several crystals collected on the same detector - not one run's - does track\n"
                         " a calibration well enough to show up a placeholder or a stale tilt in the file, and it\n"
                         " does not replace the calibration.\n"
                         " rot3 is omitted because a rotation about the beam is an exact null of this experiment\n"
                         " and the fit cannot move it.", true));
        if (result.refused_detector_tilt_deg)
            Add(s, Prose(" REFUSED_DETECTOR_TILT is where this pass's free fit of the tilt had walked to - more than\n"
                         " a degree from the tilt the pass started at, further than a mounted detector is off\n"
                         " square by. The lattice was refined again with the tilt held where the pass started,\n"
                         " and the spots indexed no fewer at that tilt than at the walked one, so the walk measured\n"
                         " nothing: REFINED_DETECTOR_TILT above is that starting tilt, not a fit. It happens on a\n"
                         " sweep whose spots reach only a few degrees of 2theta, where a tilt is a whole-pattern\n"
                         " shift the beam centre imitates exactly and nothing sets its size.", true));
        if (result.pass_count > 1)
            Add(s, Prose(fmt::format(
                    " A rotation run integrates twice: once at the geometry in the input file, then again at\n"
                    " the post-refined geometry. Every number in this report describes the pass named above,\n"
                    " whose files are {}.*; the header-geometry pass is not written.", output_prefix), true));
        doc.sections.push_back(std::move(s));

    }

    // ---------------------------------------------- 1b. SWEEPS (a joint merge of several)
    if (!result.joint_sweeps.empty()) {
        ReportSection s;
        s.title = "1b. SWEEPS";
        Add(s, KeyInt("SWEEP_COUNT", static_cast<int64_t>(result.joint_sweeps.size())));
        Add(s, KeyInt("SWEEP_REFERENCE", result.joint_reference_sweep + 1));
        if (!result.segment_decay_model.empty())
            Add(s, KeyText("SWEEP_DECAY_MODEL", result.segment_decay_model));
        for (size_t k = 0; k < result.joint_sweeps.size(); ++k) {
            const auto &w = result.joint_sweeps[k];
            const std::string p = "SWEEP_" + std::to_string(k + 1) + "_";
            const auto key = [&p](const char *name) { return p + name; };
            std::vector<std::string> names;   // the keys outlive the calls that take their c_str()
            auto text = [&](const char *name, const std::string &v) {
                names.push_back(key(name));
                Add(s, KeyText(names.back().c_str(), v));
            };
            auto real = [&](const char *name, double v, const char *fmt_) {
                names.push_back(key(name));
                Add(s, KeyReal(names.back().c_str(), v, fmt_));
            };
            auto integer = [&](const char *name, int64_t v) {
                names.push_back(key(name));
                Add(s, KeyInt(names.back().c_str(), v));
            };
            text("INPUT", w.input);
            integer("IMAGES", w.images);
            text("INCLUDED", w.included ? "TRUE" : "FALSE");
            if (!w.space_group_alone.empty())
                text("SPACE_GROUP_ALONE", w.space_group_alone);
            if (w.cell_alone)
                text("CELL", CellString(*w.cell_alone));
            if (std::isfinite(w.cc_half_alone))
                real("CC_HALF_ALONE", w.cc_half_alone, "{:.4f}");
            if (std::isfinite(w.cc_anom_alone))
                real("CC_ANOM_ALONE", w.cc_anom_alone, "{:.4f}");
            if (std::isfinite(w.completeness_alone))
                real("COMPLETENESS_ALONE", w.completeness_alone, "{:.1f}");
            if (std::isfinite(w.d_min_alone))
                real("RESOLUTION_ALONE", w.d_min_alone, "{:.2f}");
            if (std::isfinite(w.isomorphism_ratio)) {
                real("ISOMORPHISM_RATIO", w.isomorphism_ratio, "{:.3f}");
                real("ISOMORPHISM_RATIO_SE", w.isomorphism_se, "{:.3f}");
            }
            if (!w.decision.empty())
                text("DECISION", w.decision);
            if (std::isfinite(w.distance_mm))
                real("DISTANCE", w.distance_mm, "{:.2f}");
            if (std::isfinite(w.reprocessed_from_mm))
                real("REPROCESSED_FROM", w.reprocessed_from_mm, "{:.2f}");
            if (std::isfinite(w.held_out_change)) {
                real("HELD_OUT_CHANGE", w.held_out_change, "{:.4f}");
                real("HELD_OUT_CHANGE_SE", w.held_out_se, "{:.4f}");
                integer("HELD_OUT_ADDED", w.held_out_added);
            }
            if (w.included) {
                text("REINDEX_OP", w.reindex_op);
                real("REINDEX_CC", w.reindex_cc, "{:.4f}");
                integer("BATCH_FIRST", w.batch_first);
                integer("BATCH_LAST", w.batch_last);
                if (w.segment >= 0 && w.segment < static_cast<int>(result.segment_results.size())) {
                    const auto &seg = result.segment_results[w.segment];
                    if (std::isfinite(seg.scale))
                        real("SCALE", seg.scale, "{:.4f}");
                    if (std::isfinite(seg.relative_b))
                        real("RELATIVE_B", seg.relative_b, "{:.2f}");
                    if (std::isfinite(seg.isa))
                        real("ISA", seg.isa, "{:.1f}");
                    if (seg.dose_rank >= 0)
                        integer("DOSE_RANK", seg.dose_rank + 1);
                }
            }
        }
        doc.sections.push_back(std::move(s));
    }

    // ------------------------------------------------- XDS GEOMETRY KEYWORDS
    // The geometry the result was integrated at - on a rotation run the post-refined one - as the XDS.INP
    // keywords that carry it, so it can be pasted into an XDS run rather than retyped. Geometry only:
    // XDS determines the cell and the space group itself. Comment lines, like all prose here, with a
    // fixed prefix so `sed -n 's/^# XDS.INP> //p'` lifts them.
    //
    // Following the XDS conventions, Kabsch (2010) Acta Cryst. D66, 125-132: XDS places a pixel at
    //     x_lab(i,j) = (i-ORGX)*QX*X_axis + (j-ORGY)*QY*Y_axis + DETECTOR_DISTANCE*(X_axis x Y_axis)
    // in a laboratory frame that is ours (x along a column step, y along a row step, z along the beam),
    // with pixels numbered from 1 and ORGX/ORGY the foot of the perpendicular from the crystal - our PONI
    // (docs/DETECTOR_GEOMETRY.md). A tilt therefore goes out as the two detector axes, taken as
    // differences of LabCoord.
    //
    // ROTATION_AXIS is rugnux's NEGATED: rugnux turns the crystal by -phi about its axis (IndexAndRefine
    // takes the lattice to an image with GetTransformationAngle(-angle)), XDS by a right-handed +phi about
    // ROTATION_AXIS. Checked with IDXREF on two sets given this geometry: the negated axis indexes 99.5%
    // and 14% of the spots, rugnux's own sign 37% and 0.04% (the chance floor of a mis-signed spindle).
    // The axis is the one the run integrated at, after any sign rescue.
    if (std::isfinite(result.used_beam_x_pxl) && std::isfinite(result.used_distance_mm)) {
        constexpr double RAD = PI / 180.0;
        const auto &t = result.used_detector_tilt_deg;
        DiffractionExperiment x = experiment;
        x.BeamX_pxl(result.used_beam_x_pxl).BeamY_pxl(result.used_beam_y_pxl)
         .DetectorDistance_mm(result.used_distance_mm)
         .PoniRot1_rad(static_cast<float>(t[0] * RAD)).PoniRot2_rad(static_cast<float>(t[1] * RAD))
         .PoniRot3_rad(static_cast<float>(t[2] * RAD));
        const auto geom = x.GetDiffractionGeometry();
        const float bx = geom.GetBeamX_pxl(), by = geom.GetBeamY_pxl(), pixel_mm = geom.GetPixelSize_mm();
        const Coord origin = geom.LabCoord(bx, by);
        const Coord x_axis = ((geom.LabCoord(bx + 1.0f, by) - origin) / pixel_mm).Normalize();
        const Coord y_axis = ((geom.LabCoord(bx, by + 1.0f) - origin) / pixel_mm).Normalize();

        std::string k;
        const auto line = [&k](const std::string &l) { k += " XDS.INP> " + l + "\n"; };
        line(fmt::format("ORGX= {:.2f}  ORGY= {:.2f}", bx + 1.0f, by + 1.0f));
        line(fmt::format("DETECTOR_DISTANCE= {:.3f}", geom.GetDetectorDistance_mm()));
        if (t[0] != 0.0 || t[1] != 0.0 || t[2] != 0.0) {
            line(fmt::format("DIRECTION_OF_DETECTOR_X-AXIS= {:.6f} {:.6f} {:.6f}", x_axis.x, x_axis.y, x_axis.z));
            line(fmt::format("DIRECTION_OF_DETECTOR_Y-AXIS= {:.6f} {:.6f} {:.6f}", y_axis.x, y_axis.y, y_axis.z));
        }
        line(fmt::format("INCIDENT_BEAM_DIRECTION= 0 0 1  X-RAY_WAVELENGTH= {:.6f}", geom.GetWavelength_A()));
        if (const auto gonio = experiment.GetGoniometer()) {
            const Coord axis = -result.used_rotation_axis.value_or(gonio->GetAxis());
            // + 0.0f: no "-0.000000" from a negated zero.
            line(fmt::format("ROTATION_AXIS= {:.6f} {:.6f} {:.6f}", axis.x + 0.0f, axis.y + 0.0f, axis.z + 0.0f));
        }
        k.pop_back();

        ReportSection s;
        s.title = "XDS GEOMETRY KEYWORDS";
        Add(s, Prose(" The geometry this result was integrated at, as XDS.INP keywords - ORGX/ORGY numbered from\n"
                     " 1, ROTATION_AXIS in XDS's sense of rotation. Geometry only; XDS determines the cell and\n"
                     " space group itself. Lift them with:  sed -n 's/^# XDS.INP> //p' <this file>"));
        Add(s, Blank());
        Add(s, Prose(k));
        doc.sections.push_back(std::move(s));
    }

    // ------------------------------------------------------------- 2. CRYSTAL
    {
        ReportSection s;
        s.title = "2. CRYSTAL";
        // The share of frames the per-image indexer took. A stills measure: a rotation run indexes the
        // sweep as a whole and integrates every frame on that lattice, so on sparse frames it can read
        // 0 while the whole sweep merges.
        if (result.indexing_rate.has_value())
            Add(s, KeyReal("INDEXING_RATE", *result.indexing_rate, "{:.4f}", rotation));
        // The same as counts: the images the per-image indexer indexed and the lattices it indexed on them
        // (a stills measure, as the rate), and the images integrated - each on its main lattice alone.
        if (result.images_indexed)
            Add(s, KeyInt("IMAGES_INDEXED", *result.images_indexed, rotation));
        if (result.lattices_indexed)
            Add(s, KeyInt("LATTICES_INDEXED", *result.lattices_indexed, rotation));
        if (result.images_integrated)
            Add(s, KeyInt("IMAGES_INTEGRATED", *result.images_integrated));
        Add(s, KeyBool("LATTICE_FOUND", result.consensus_cell.has_value()));
        if (!result.indexing_ambiguity_operators.empty())
            Add(s, KeyText("INDEXING_AMBIGUITY_OPERATORS", result.indexing_ambiguity_operators));
        // Serial stills: the indexing ambiguity, resolved from the data - and against the reference where one
        // was given (DATA_DISAGREES is then the number of crystals the data and their cells put into another
        // indexing than the reference alone would).
        if (result.ambiguity_reference_free) {
            Add(s, KeyText("INDEXING_AMBIGUITY_RESOLVED",
                           result.ambiguity_reference_free_applied ? "data" : "reference"));
            Add(s, KeyInt("AMBIGUITY_CRYSTALS", static_cast<int64_t>(result.ambiguity_crystals)));
            Add(s, KeyInt(result.ambiguity_reference_free_applied ? "AMBIGUITY_REINDEXED"
                                                                  : "AMBIGUITY_DATA_DISAGREES",
                          static_cast<int64_t>(result.ambiguity_reindexed)));
            Add(s, KeyReal("AMBIGUITY_SEPARATION_SIGMA", result.ambiguity_separation_sigma, "{:.2f}"));
            Add(s, KeyReal("AMBIGUITY_DECIDED_FRACTION", result.ambiguity_decided_fraction, "{:.3f}"));
            Add(s, KeyReal("AMBIGUITY_TIME_S", result.ambiguity_time_s, "{:.3f}", /*dev=*/true));
        }
        if (result.consensus_cell.has_value())
            Add(s, KeyText("UNIT_CELL_CONSTANTS", CellString(*result.consensus_cell)));
        // Serial stills: whether the frames on the run's cell were one crystal form or two, and the other
        // one, left out of the merge.
        if (result.other_cell_form) {
            const OtherCellForm &f = *result.other_cell_form;
            Add(s, KeyInt("CELL_FORMS", f.frames > 0 ? 2 : 1));
            if (f.frames > 0) {
                const double share = static_cast<double>(f.frames) / static_cast<double>(f.of);
                Add(s, KeyInt("OTHER_CELL_FORM_FRAMES", static_cast<int64_t>(f.frames)));
                Add(s, KeyReal("OTHER_CELL_FORM_FRACTION", share, "{:.3f}"));
                if (f.cell)
                    Add(s, KeyText("OTHER_CELL_FORM_CELL", CellString(*f.cell)));
                Warn(doc, PathologyCode::CELL_FORMS, fmt::format(
                        "The frames hold two crystal forms: {} of the {} indexed frames on the run's cell ({:.0f}%) "
                        "refined to another cell{} and are left out of the merge{}; {}", f.frames, f.of,
                        100.0 * share, f.cell ? " (" + CellString(*f.cell) + ")" : std::string(),
                        share < 0.5 ? ", which is of the major form" : "", OtherFormHint(f)));
            }
        }
        // The cell's e.s.d.s as XDS's E.S.D. OF CELL PARAMETERS (CellEsd.h): the written one (the .ins's
        // ZERR, the mmCIF's _cell.*_esd) is per parameter the larger of the least-squares e.s.d. and the
        // scatter of the cells fitted on blocks of frames.
        if (result.cell_esd.has_value()) {
            const CellEsd &e = *result.cell_esd;
            const auto esd_string = [](const std::array<double, 6> &v) {
                return fmt::format("{:.2E} {:.2E} {:.2E} {:.2E} {:.2E} {:.2E}", v[0], v[1], v[2], v[3], v[4], v[5]);
            };
            Add(s, KeyText("CELL_ESD", esd_string(e.esd)));
            Add(s, KeyText("CELL_ESD_LSQ", esd_string(e.esd_lsq)));
            if (e.esd_blocks)
                Add(s, KeyText("CELL_ESD_BLOCKS", esd_string(*e.esd_blocks)));
            Add(s, KeyInt("CELL_ESD_BLOCK_COUNT", e.blocks));
            Add(s, KeyInt("CELL_ESD_REFLECTIONS", e.reflections));
            Add(s, KeyInt("CELL_ESD_OBSERVATIONS", e.observations, /*dev=*/true));
            Add(s, KeyText("CELL_ESD_THETA_RANGE_DEG", fmt::format("{:.2f} {:.2f}", e.theta_min_deg, e.theta_max_deg)));
            Add(s, KeyText("CELL_DSPACING_FIT", CellString(e.fitted), /*dev=*/true));
        }
        // Kabsch's sigma_M, the Gaussian e.s.d. of the rocking width in degrees - XDS's
        // REFLECTING_RANGE_E.S.D. - that the merge computed partiality from.
        if (std::isfinite(result.mosaicity_deg)) {
            Add(s, KeyReal("MOSAICITY_DEG", result.mosaicity_deg, "{:.3f}"));
            Add(s, KeyReal("MOSAICITY_DEG_P10", result.mosaicity_deg_p10, "{:.3f}"));
            Add(s, KeyReal("MOSAICITY_DEG_P90", result.mosaicity_deg_p90, "{:.3f}"));
        }
        if (result.space_group.has_value()) {
            Add(s, KeyInt("SPACE_GROUP_NUMBER", result.space_group->number));
            // The number alone does not name the setting, and the search can return one that is not
            // gemmi's reference setting - P 1 1 2_1 and P 1 2_1 1 are both number 4, different axes.
            Add(s, KeyText("SPACE_GROUP_NAME", result.space_group->xhm()));
        }
        // The setting the files are in, and what chose it; the operator is h,k,l where the files are
        // on the axes the space group was determined on.
        if (!result.setting_source.empty()) {
            Add(s, KeyText("SETTING_OPERATOR", result.setting_operator));
            Add(s, KeyEnum("SETTING_SOURCE", result.setting_source,
                           {"STANDARD", "CELL", "SPACE_GROUP", "MODEL", "REFERENCE"}));
        }
        // The best Sohncke group for the same data, written on every run and not only where it differs.
        // A crystal built from chiral molecules - any protein - has no glide plane and no inversion
        // centre, so where the search names a group carrying one, this is the answer that crystal could
        // actually have; where it does not, this repeats SPACE_GROUP_NAME. Both cases write the key,
        // because a reader who knows their sample is a protein has to be able to grep one name rather
        // than decide first whether the run found a glide.
        if (result.space_group_search.has_value()
            && result.space_group_search->sohncke_space_group.has_value())
            Add(s, KeyText("SOHNCKE_SPACE_GROUP",
                           result.space_group_search->sohncke_space_group->xhm()));
        // This fired on every --mode scale run, falsely: that path never fills indexing_rate, because
        // the lattice comes from the input file, and a missing optional read as a measured zero.
        // ...and a rotation run can index the sweep with no single frame indexing on its own.
        if (result.indexing_rate.has_value() && *result.indexing_rate <= 0.0f && !result.rotation_lattice_found)
            Warn(doc, PathologyCode::NO_LATTICE,
                 "No image indexed - no crystal lattice was determined from this dataset");

        // What the data could NOT decide, beside what they did. SPACE_GROUP_NAME is a scalar and reads
        // like a determination; where several groups predict the same absences it is one of them,
        // chosen by convention, so the ambiguity has to survive the same grep.
        std::string alts;
        if (result.space_group_search.has_value() && result.space_group.has_value())
            for (const auto &alt : result.space_group_search->alternatives)
                if (alt.number != result.space_group->number)
                    alts += (alts.empty() ? "" : " | ") + alt.xhm();
        Add(s, KeyText("SPACE_GROUP_ALTERNATIVES", alts.empty() ? "NONE" : alts));
        // The achiral answer, where the Sohncke group was written by convention: the groups with a
        // mirror or an inversion centre that extinguish nothing these absences did not, so nothing
        // measured here separates them from SPACE_GROUP_NAME. The group a salt or a small molecule
        // is refined in is usually one of these (rock salt: F 4 3 2 written, F m -3 m true).
        if (result.space_group_search.has_value() && result.space_group.has_value()
            && result.space_group->is_sohncke()) {
            std::string achiral;
            for (const auto &alt : AchiralAlternatives(*result.space_group))
                achiral += (achiral.empty() ? "" : " | ") + alt.xhm();
            Add(s, KeyText("SPACE_GROUP_ACHIRAL_ALTERNATIVES", achiral.empty() ? "NONE" : achiral));
        }

        // The centre of symmetry of a glide group, and the intensity statistics read for it. Where the
        // absences settle it this says so; where a group with the same absences and the other answer
        // exists (C2/c and Cc), it says which one was written and on what grounds, and the other is in
        // SPACE_GROUP_ALTERNATIVES.
        if (!result.space_group_centre.empty())
            Add(s, KeyEnum("SPACE_GROUP_CENTRE", result.space_group_centre,
                           {"IMPLIED_BY_ABSENCES", "ABSENT_BY_ABSENCES", "NOT_DETERMINED", "ABSENT_BY_STATISTICS"}));
        if (result.space_group_centre == "NOT_DETERMINED" || result.space_group_centre == "ABSENT_BY_STATISTICS")
            Add(s, KeyBool("CENTRE_TWINNING_EXCLUDED", result.centre_twinning_excluded));
        if (result.centre_statistics.has_value() && result.centre_statistics->n_general > 0) {
            const auto &c = *result.centre_statistics;
            Add(s, KeyInt("CENTRE_STATISTICS_REFLECTIONS", c.n_general));
            if (c.l_pairs > 0 && c.n_control > 0 && (c.mean_abs_l.centric != c.mean_abs_l.acentric)) {
                Add(s, KeyReal("CENTRE_STATISTICS_L", c.mean_abs_l.measured, "{:.3f}"));
                Add(s, KeyReal("CENTRE_STATISTICS_L_F", c.mean_abs_l.f, "{:.2f}"));
                Add(s, KeyReal("CENTRE_STATISTICS_E2_MINUS_1", c.mean_abs_e2_minus_1.measured, "{:.3f}"));
                Add(s, KeyReal("CENTRE_STATISTICS_E2_MINUS_1_F", c.mean_abs_e2_minus_1.f, "{:.2f}"));
                Add(s, KeyReal("CENTRE_STATISTICS_NZ01", c.n_z_01.measured, "{:.3f}"));
                Add(s, KeyReal("CENTRE_STATISTICS_NZ01_F", c.n_z_01.f, "{:.2f}"));
                Add(s, KeyReal("CENTRE_STATISTICS_CONTROL_F", c.control_mean_abs_e2_minus_1.f, "{:.2f}"));
            }
            Add(s, KeyEnum("CENTRE_STATISTICS_VERDICT",
                           !c.applicable ? "NOT_APPLICABLE" : c.reads_acentric ? "ACENTRIC" : "INCONCLUSIVE",
                           {"ACENTRIC", "INCONCLUSIVE", "NOT_APPLICABLE"}));
            Add(s, Prose(
                    " CENTRE_STATISTICS_* read whether the intensity distribution has a centre of symmetry,\n"
                    " on the general reflections (no operator of the Laue class but the identity fixes them).\n"
                    " Each _F places the statistic between what these reflections would read acentric (0) and\n"
                    " centric (1), simulated with their own shell means and sigmas: <|L|> (Padilla & Yeates),\n"
                    " <|E^2-1|> and N(0.1), the fraction with E^2 < 0.1. CONTROL_F is the reflections centric in\n"
                    " every candidate, and must read centric. NOT_APPLICABLE where a reading falls outside\n"
                    " -0.3..1.3 - few heavy atoms on special positions read beyond centric - or the control\n"
                    " does not read centric; ACENTRIC where all three read acentric. A twinned crystal reads\n"
                    " acentric whether it has a centre or not, so this decides nothing on its own."));
        }
        if (result.space_group_centre == "NOT_DETERMINED")
            Add(s, Prose(
                    " SPACE_GROUP_CENTRE is NOT_DETERMINED: SPACE_GROUP_ALTERNATIVES holds a group with\n"
                    " exactly the absences of SPACE_GROUP_NAME and no centre of symmetry. Friedel's law hides\n"
                    " the centre from the symmetry of the merged intensities, so these data cannot separate\n"
                    " the two; the centrosymmetric one is what the .mtz/.cif/.hkl carry, because a missed\n"
                    " centre is the common error in small-molecule work. The intensity distribution would\n"
                    " override that only when it read ACENTRIC with twinning ruled out by the lattice.\n"
                    " Structure solution and refinement decide it."));
        else if (result.space_group_centre == "ABSENT_BY_ABSENCES" && result.space_group_search.has_value()
                 && std::ranges::any_of(result.space_group_search->alternatives,
                                        [](const gemmi::SpaceGroup &a) { return !a.is_sohncke(); }))
            Add(s, Prose(
                    " SPACE_GROUP_ALTERNATIVES holds a group with exactly the absences of SPACE_GROUP_NAME,\n"
                    " and no centre of symmetry either (I-42d and I4_1md): what separates them - a mirror in\n"
                    " place of a 2-fold - extinguishes nothing, so these data cannot separate them, and the\n"
                    " centre statistics do not apply. The lowest-numbered is what the .mtz/.cif/.hkl carry: a\n"
                    " convention, not a measurement. Structure solution and refinement decide it."));
        else if (result.space_group_centre == "ABSENT_BY_STATISTICS")
            Add(s, Prose(
                    " SPACE_GROUP_CENTRE is ABSENT_BY_STATISTICS: a centrosymmetric group with the same\n"
                    " absences exists (in SPACE_GROUP_ALTERNATIVES), but the intensity distribution reads\n"
                    " acentric on all three statistics and the lattice rules twinning out - the metric admits\n"
                    " no rotation beyond the Laue class and no twin-domain lattice was found."));

        // ...and WHICH axis is open, which the list of names above does not say. A screw the data
        // could not test is not a near miss between two groups - it is a question nobody asked, and
        // the group that gets written is the one claiming no screw, by convention. Say the axis, say
        // why, and leave SPACE_GROUP_NAME and the written files exactly as they are: a reflection
        // file cannot hold "maybe a screw".
        std::string undet;
        if (result.space_group_search.has_value())
            for (const auto &u : result.space_group_search->undetermined_screws)
                undet += (undet.empty() ? "" : " ") + std::string(1, u.axis);
        Add(s, KeyText("SPACE_GROUP_SCREW_UNDETERMINED", undet.empty() ? "NONE" : undet,
                       undet.empty()));
        if (!undet.empty() && result.space_group_search.has_value()) {
            std::string why;
            for (const auto &u : result.space_group_search->undetermined_screws)
                why += fmt::format(
                        "\n   {}: the {} row {}", u.axis, u.row_label,
                        u.n_observed == 0
                            ? "holds no reflections in this merge at all, so a screw along this axis\n"
                              "      was never tested - the row was not recorded (it can lie in the "
                              "spindle's blind\n      cone, or outside the resolution range)."
                        : u.n_control == 0
                            ? fmt::format("holds {} reflection(s) but no control class to judge their\n"
                                          "      strength against, so how weak they are says nothing.",
                                          u.n_observed)
                            : fmt::format("does not separate the candidates ({} absent, {} control).",
                                          u.n_absent, u.n_control));
            Add(s, Prose(fmt::format(
                    " SPACE_GROUP_SCREW_UNDETERMINED names the axes whose SCREW these data could not\n"
                    " decide at all:{}\n"
                    " On those axes SPACE_GROUP_NAME is not an answer - the answer is it or any of\n"
                    " SPACE_GROUP_ALTERNATIVES, and no measurement here chooses. The group claiming no\n"
                    " screw on those axes is what the .mtz/.cif/.hkl carry, because a\n"
                    " reflection file must name one group. To settle it, collect the missing row: a\n"
                    " different crystal orientation, or a sweep that reaches it.", why)));
        }

        // The hand is a separate question from the alternatives, decidable from the 22 groups' numbers
        // alone. Written only where the group HAS an enantiomorphic partner: on every other group the
        // answer is NOT_APPLICABLE, which answers a question nobody asked.
        const bool enantiomorphic = result.space_group.has_value()
                                    && result.space_group->is_enantiomorphic();
        if (!enantiomorphic)
            Add(s, KeyEnum("SPACE_GROUP_ENANTIOMORPH", "NOT_APPLICABLE",
                           {"NOT_APPLICABLE", "UNDETERMINED", "GIVEN", "ASSUMED_FROM_MODEL"}, true));
        if (enantiomorphic) {
            const char *enantiomorph = "UNDETERMINED";
            const auto &mv = result.model_validation;
            // ASSUMED, not determined: nothing here measured the hand. A model that fits carries prior
            // chemical knowledge these intensities do not - and cannot, since |Fcalc| is invariant
            // under the change of hand - so taking its group is an assertion, not a measurement.
            // Molecular replacement tells the two groups apart by where it places the copies, as surely as
            // the rigid body does by its fit: where it placed the model in the group written, the same.
            const bool mr_placed_here = result.model_placement == "MR"
                                        && result.model_prior->candidates[result.model_prior->chosen].space_group.number
                                           == result.space_group->number;
            if ((mv.has_value() && mv->ok && mv->model_fits
                 && (mv->adopted_model_enantiomorph
                     || mv->model_space_group_number == result.space_group->number))
                || mr_placed_here)
                enantiomorph = "ASSUMED_FROM_MODEL";
            else if (!result.space_group_search.has_value())
                enantiomorph = "GIVEN";       // -S, or a reference MTZ: the user's assertion
            Add(s, KeyEnum("SPACE_GROUP_ENANTIOMORPH", enantiomorph,
                           {"UNDETERMINED", "GIVEN", "ASSUMED_FROM_MODEL"}));
        }
        // A higher point group whose operators the intensities confirmed and whose promotion was
        // refused - written only when there was one, because a refusal is exactly the case where a
        // user might want to try the higher group as well.
        const bool refused = result.space_group_search.has_value()
                             && !result.space_group_search->refused_point_group_hm.empty();
        if (refused) {
            Add(s, KeyText("SPACE_GROUP_REFUSED_POINT_GROUP",
                           result.space_group_search->refused_point_group_hm));
            Add(s, KeyText("SPACE_GROUP_REFUSED_REASON", result.space_group_search->refused_reason));
            // The hypotheses the refusal leaves, which no intensity statistic separates (each, perfectly
            // twinned by its law, merges into the refused group alike) - for a model to decide.
            if (!result.symmetry_hypotheses.empty()) {
                Add(s, KeyInt("SYMMETRY_HYPOTHESES", static_cast<int64_t>(result.symmetry_hypotheses.size())));
                for (size_t i = 0; i < result.symmetry_hypotheses.size(); i++) {
                    const auto &h = result.symmetry_hypotheses[i];
                    Add(s, KeyText(fmt::format("SYMMETRY_HYPOTHESIS_{}", i + 1).c_str(),
                                   fmt::format("{} | {} | {} | {}", h.space_group,
                                               h.twin_law.empty() ? "NONE" : h.twin_law, h.kind,
                                               h.tested_by_model && result.ModelPlaced() ? "TESTED_BY_MODEL"
                                                                                          : "UNTESTED")));
                }
                Add(s, Prose(fmt::format(
                        " The refused {} leaves these symmetry hypotheses: the adopted group, untwinned and twinned\n"
                        " by a law of the refused group outside it, and each other index-2 subgroup of the refused\n"
                        " group perfectly twinned by a law of its coset. All of them merge into the refused group\n"
                        " alike, so the intensities cannot choose; a model can (--model, --mr). A sibling's group\n"
                        " is named without screws, which the model or the axial rows decide.",
                        result.space_group_search->refused_point_group_hm)));
            }
        } else {
            Add(s, KeyText("SPACE_GROUP_REFUSED_POINT_GROUP", "NONE", true));
        }

        if (result.post_refine.has_value()) {
            const auto &pr = *result.post_refine;
            Add(s, KeyInt("POSTREFINE_EVENTS_USED", pr.events_used));
            Add(s, KeyInt("POSTREFINE_OBS_USED", pr.obs_used));
            Add(s, KeyBool("POSTREFINE_CELL_COMMITTED", pr.cell_refined));
            Add(s, KeyBool("POSTREFINE_DETECTOR_COMMITTED", pr.detector_refined));
            Add(s, KeyText("POSTREFINE_DISTANCE", fmt::format("{:.3f} -> {:.3f}", pr.distance_before_mm,
                                                              pr.distance_after_mm)));
            // TRUE where the fit left the distance at the header because freeing it did not lower the
            // held-out residual beyond the noise of that comparison - the data do not determine it.
            Add(s, KeyBool("POSTREFINE_DISTANCE_HELD", pr.distance_held));
            Add(s, KeyText("POSTREFINE_BEAM_CENTRE",
                           fmt::format("{:.2f} {:.2f} -> {:.2f} {:.2f}", pr.beam_x_before_px,
                                       pr.beam_y_before_px, pr.beam_x_after_px, pr.beam_y_after_px)));
            // Which test refused the fit, where one did. Every refusal leaves the same geometry - the
            // header's - so without this the report cannot tell a fit that was thrown away from one that
            // never wanted to move, and a refusal is the one case where the number worth reading is the
            // one that was thrown away.
            if (!pr.refused_reason.empty())
                Add(s, KeyText("POSTREFINE_REFUSED", pr.refused_reason));
            Add(s, KeyReal("GONIOMETER_ROTATION_SCALE", pr.rotation_scale, "{:.5f}"));
            Add(s, KeyBool("GONIOMETER_ROTATION_SCALE_SUSPECT", pr.rotation_scale_suspect));
            if (pr.rotation_scale_suspect)
                Warn(doc, PathologyCode::GONIO_SCALE, fmt::format(
                        "The goniometer turned by a factor {:.5f} of the angles stored in the file - the "
                        "stage rotation looks mis-calibrated by {:+.2f}%. The correction was applied to "
                        "this run, but the fault is in the hardware and should be fixed there",
                        pr.rotation_scale, 100.0 * (pr.rotation_scale - 1.0)));
        }

        Add(s, KeyEnum("SPACE_GROUP_SEARCH",
                       result.space_group_search.has_value() ? "DE_NOVO"
                       : result.space_group.has_value() ? "FIXED" : "NONE",
                       {"DE_NOVO", "FIXED", "NONE"}));

        Add(s, Blank());
        if (result.space_group_search.has_value()) {
            const auto &search = *result.space_group_search;
            // The compact form, composed here from the search result rather than taken from its text
            // helper, so the default report says what was decided and on what margin without the
            // operator and candidate tables that justify it.
            std::string line = fmt::format(" Point group {} from the intensity correlations",
                                           search.point_group_hm);
            // A bound the adopted group EXCEEDS is a gate that fired and was overridden - the point group
            // was taken from the other search arm - and must not read as the margin of a pass.
            if (std::isfinite(search.h_ratio))
                line += search.h_ratio > search.h_ratio_bound
                        ? fmt::format(";\n twin-law H ratio {:.2f} EXCEEDS its bound of {:.2f} - that gate fired "
                                      "and was overridden", search.h_ratio, search.h_ratio_bound)
                        : fmt::format(";\n twin-law H ratio {:.2f} against a bound of {:.2f}",
                                      search.h_ratio, search.h_ratio_bound);
            // The best-operator R gate is the one that applies once two operators are confirmed, i.e.
            // above order 2 (the first step out of P1 is judged on the noise floor instead).
            if (search.point_group_order > 2 && std::isfinite(search.r_contrast)
                && search.r_contrast_bound > 0.0 && search.r_contrast < search.r_contrast_bound)
                line += fmt::format(";\n added-operator R contrast {:.2f} is BELOW its bound of {:.2f} - "
                                    "that gate fired and was overridden", search.r_contrast,
                                    search.r_contrast_bound);
            line += ".\n The space group follows from the systematic absences.";
            if (!alts.empty())
                line += fmt::format("\n These data cannot separate it from {} - both are consistent with"
                                    " every absence\n measured here.", alts);
            Add(s, Prose(line));
            if (enantiomorphic && !alts.empty() && alts.find('|') == std::string::npos)
                Add(s, Prose(" The pair differs only in the hand of the screw axis, which merged intensities\n"
                             " cannot name. Molecular replacement settles it: one of the two refines and the\n"
                             " other does not - the normal outcome for a chiral group, not a failure of the\n"
                             " run."));
            if (!result.space_group_arm_override.empty()) {
                Add(s, KeyText("SPACE_GROUP_ARM_OVERRIDE", result.space_group_arm_override));
                Add(s, Prose(fmt::format(" The two search merges disagreed and the higher point group was taken:\n {}.",
                                         result.space_group_arm_override)));
            }
            if (!result.twin_zone_decision.empty()) {
                Add(s, KeyText("TWIN_ZONE_DECISION", result.twin_zone_decision));
                Add(s, Prose(" A twin gate refused this promotion, and the twin-immune zone of the operators it\n"
                             " adds decided it (reflections a twin law cannot touch: centric if the operators\n"
                             " are real or a pseudo-symmetry close to exact, acentric if they are a twin law or\n"
                             " a looser pseudo-symmetry; read less what the acentric control shows the\n"
                             " normalisation to add; margin 20 nats):\n"
                             " " + result.twin_zone_decision + "."));
            }
            if (refused)
                Add(s, Prose(fmt::format(
                        " A promotion to {} was refused: {}.\n"
                        " If the higher symmetry is expected here, it is worth re-running with -S to force\n"
                        " it and comparing.", search.refused_point_group_hm, search.refused_reason)));
            // The full evidence - operator correlations, the ranked candidate table, the screw
            // conditions zone by zone - is what a person diagnosing a symmetry call needs and nothing
            // a person deciding whether to recollect can act on.
            Add(s, Prose("\n" + SearchSpaceGroupResultToText(search), true));

            // A centering the data could not test must not read like one they confirmed. The group may
            // still be right - the lattice metric says so - but nothing in these intensities backs it.
            if (search.best_space_group.has_value())
                for (const auto &c : search.candidates)
                    if (c.space_group.number == search.best_space_group->number && c.centering_untested)
                        Warn(doc, PathologyCode::CENTERING_UNTESTED, fmt::format(
                                "The {} centering of {} was NOT confirmed from these data: the crystal was "
                                "indexed and integrated on the primitive sub-cell, so the reflections a "
                                "{}-centred lattice extinguishes are not in this merge at all. It comes "
                                "from the lattice metric. The point group is confirmed from the "
                                "intensities; the centering is not",
                                search.best_space_group->centring_type(),
                                search.best_space_group->short_name(),
                                search.best_space_group->centring_type()));
        } else if (result.space_group.has_value()) {
            Add(s, Prose(" The space group was given, not determined here."));
        } else {
            Add(s, Prose(" No space group was determined."));
        }
        doc.sections.push_back(std::move(s));
    }

    // -------------------------------------------------------- 3. MERGED DATA
    // Facts the SUMMARY needs, measured while this section is built.
    bool unusable_merge = false;
    bool completeness_narrower = false;   // the signal range is coarser than what was written
    CompletenessInRange completeness_fit;
    std::optional<double> fitted_resolution;
    std::vector<std::pair<std::string, std::string>> advice;   // (code, sentence), decided in section 4
    {
        ReportSection s;
        s.title = "3. MERGED DATA";
        if (!merged) {
            Add(s, KeyEnum("MERGE", "NOT_PERFORMED", {"PERFORMED", "NOT_PERFORMED"}));
            Add(s, Blank());
            Add(s, Prose(fmt::format(
                    " No scaling or merging was performed on this run, so there are no merging statistics,\n"
                    " no error model and no sweep-quality diagnosis. The integrated reflections are in\n"
                    " {}_process.h5.", output_prefix)));
        } else {
            const auto &ms = result.merge_statistics;
            const auto &o = ms.overall;
            const double cc_target = experiment.GetScalingSettings().GetResolutionCCTarget();

            Add(s, KeyEnum("MERGE", "PERFORMED", {"PERFORMED", "NOT_PERFORMED"}));
            // The images whose observations are in the merged data - the merged column of <prefix>_plot.txt.
            if (!ms.image_merged.empty())
                Add(s, KeyInt("IMAGES_MERGED", std::ranges::count(ms.image_merged, uint8_t{1})));
            Add(s, KeyText("INCLUDE_RESOLUTION_RANGE", fmt::format("{:.3f} {:.3f}", o.d_max, o.d_min)));

            // FITTED_RESOLUTION is presented by this report as "the number to quote", so it must not
            // be quotable when the curve it was read off never behaved like a fall-off. A fit finer
            // than the finest shell that still reaches the target asserts a resolution the shell
            // table on this very page refutes.
            // The number to quote is the fit on the standard CC1/2 the shell table prints (rotation: the
            // plain fit); the cut applied is made on the internal weighted fit, reported as
            // FITTED_RESOLUTION_INTERNAL where the two exist. Stills have only the one, already unweighted.
            const bool plain = result.resolution_fit_plain_A.has_value();
            const std::optional<double> quoted_fit = plain ? result.resolution_fit_plain_A : result.resolution_fit_A;
            const double finest_supported = FinestSupportedShell(ms, cc_target, plain);
            const double crossing_limit = CrossingShellLimit(ms, cc_target, plain);
            const double climbs_back = CCHalfClimbsBackAboveTarget(ms, cc_target, plain);
            std::string fit_suppressed;
            // Only where there are shells to judge the fit against; with no table there is no
            // evidence either way, and suppressing on no evidence is its own false claim.
            if (!ms.shells.empty()) {
                if (climbs_back > 0.0)
                    fit_suppressed = fmt::format(
                            "CC1/2 falls below the cut's target of {:.2f} and then climbs back above it"
                            " at {:.2f} A, so this curve is not a fall-off and no one resolution can be"
                            " read off it", cc_target, climbs_back);
                else if (quoted_fit) {
                    if (crossing_limit == 0.0)
                        fit_suppressed = fmt::format(
                                "CC1/2 never reaches the cut's target of {:.2f} in any shell, so there is"
                                " no fall-off to fit", cc_target);
                    else if (*quoted_fit < crossing_limit - 1e-6)
                        fit_suppressed = fmt::format(
                                "the fit reads {:.2f} A, finer than the shell where CC1/2 falls below"
                                " {:.2f} ({:.2f} A), so the curve it was read off is not a fall-off",
                                *quoted_fit, cc_target, crossing_limit);
                    else
                        fitted_resolution = *quoted_fit;
                }
            }
            if (fitted_resolution)
                Add(s, KeyReal("FITTED_RESOLUTION", *fitted_resolution, "{:.2f}"));
            // Internal: the fit the applied cut was made on (the weighted CC1/2), printed as fitted, without
            // the suppression above; and the limit the plain fit would have written.
            if (plain && result.resolution_fit_A)
                Add(s, KeyReal("FITTED_RESOLUTION_INTERNAL", *result.resolution_fit_A, "{:.2f}"));
            if (result.resolution_cut_plain_A)
                Add(s, KeyReal("RESOLUTION_CUT_PLAIN", *result.resolution_cut_plain_A, "{:.2f}"));

            Add(s, KeyBool("FRIEDELS_LAW", experiment.GetScalingSettings().GetMergeFriedel()));
            Add(s, KeyInt("UNIQUE_REFLECTIONS", o.unique_reflections));
            Add(s, KeyInt("TOTAL_OBSERVATIONS", o.total_observations));
            // Outlier rejection drops observations from the merge AND from R_meas and the CC1/2
            // half-sets, so a run that rejects too much scores BETTER on every other number here.
            Add(s, KeyInt("OBSERVATIONS_REJECTED", ms.n_observations_rejected));
            // Rejected on a first merge, before the corrections were fitted again without them: not in
            // TOTAL_OBSERVATIONS, nor in the count above.
            Add(s, KeyInt("OBSERVATIONS_REJECTED_BEFORE_REFIT", ms.n_observations_rejected_before_refit));
            // Rocking events whose spot held a saturated pixel: not a measurement, left out (XDS's OVERLOAD).
            Add(s, KeyInt("OBSERVATIONS_REJECTED_OVERLOAD", ms.n_reflections_rejected_overloaded));
            // The part of those removed as improbable under Wilson statistics (an observation with no
            // symmetry mates to be judged against, or out-voting them); each is listed in the developer
            // report.
            Add(s, KeyInt("OBSERVATIONS_REJECTED_WILSON", static_cast<int64_t>(ms.wilson_rejected.size())));
            if (!ms.wilson_rejected.empty()) {
                std::string list = " Observations rejected by the Wilson test:\n"
                                   "      h    k    l      d     E^2    image        x        y\n";
                constexpr size_t MAX_ROWS = 100;
                for (size_t i = 0; i < std::min(ms.wilson_rejected.size(), MAX_ROWS); ++i) {
                    const auto &w = ms.wilson_rejected[i];
                    list += fmt::format(" {:6d} {:4d} {:4d} {:6.3f} {:7.1f} {:8.1f} {:8.1f} {:8.1f}\n",
                                        w.h, w.k, w.l, w.d, w.e2, w.image, w.x, w.y);
                }
                if (ms.wilson_rejected.size() > MAX_ROWS)
                    list += fmt::format(" ... and {} more\n", ms.wilson_rejected.size() - MAX_ROWS);
                Add(s, Prose(list, true));
            }
            // One rule for every quantity: a run that did not measure it writes NO key, rather than
            // the word "nan" or a zero that reads as a measured absence.
            if (o.possible_unique_reflections > 0)
                Add(s, KeyReal("COMPLETENESS",
                               100.0 * o.unique_reflections / o.possible_unique_reflections, "{:.1f}"));
            if (o.unique_reflections > 0)
                Add(s, KeyReal("MULTIPLICITY",
                               static_cast<double>(o.total_observations) / o.unique_reflections, "{:.2f}"));
            if (std::isfinite(o.mean_i_over_sigma))
                Add(s, KeyReal("I_OVER_SIGMA", o.mean_i_over_sigma, "{:.2f}"));
            if (std::isfinite(o.r_meas))
                Add(s, KeyReal("R_MEAS", o.r_meas, "{:.4f}"));
            if (std::isfinite(o.r_meas_weighted))
                Add(s, KeyReal("R_MEAS_WEIGHTED", o.r_meas_weighted, "{:.4f}"));
            if (std::isfinite(o.r_merge))
                Add(s, KeyReal("R_MERGE", o.r_merge, "{:.4f}"));
            if (std::isfinite(o.r_pim))
                Add(s, KeyReal("R_PIM", o.r_pim, "{:.4f}"));
            if (std::isfinite(o.cc_half))
                Add(s, KeyReal("CC_HALF", o.cc_half, "{:.4f}"));
            if (std::isfinite(CCStar(o.cc_half)))
                Add(s, KeyReal("CC_STAR", CCStar(o.cc_half), "{:.4f}"));
            if (std::isfinite(o.r_split))
                Add(s, KeyReal("R_SPLIT", o.r_split, "{:.4f}"));
            if (std::isfinite(o.cc_half_split))
                Add(s, KeyReal("CC_HALF_SPLIT", o.cc_half_split, "{:.4f}"));
            if (std::isfinite(o.abs_diff_over_sigma_anomalous))
                Add(s, KeyReal("SIGANO", o.abs_diff_over_sigma_anomalous, "{:.3f}"));
            if (std::isfinite(o.cc_anom)) {
                Add(s, KeyReal("CC_ANOM", o.cc_anom, "{:.4f}"));
                Add(s, KeyInt("CC_ANOM_PAIRS", o.cc_anom_pairs));
            }
            // Internal (--developer): the CCanom of frame-whole halves, which a stills merge's CC_ANOM already is.
            if (const double frames = rotation ? o.cc_anom_frame_halves : o.cc_anom; std::isfinite(frames))
                Add(s, KeyReal("CC_ANOM_FRAME_HALVES", frames, "{:.4f}", true));
            if (std::isfinite(o.anomalous_measurability))
                Add(s, KeyReal("ANOM_MEASURABILITY", o.anomalous_measurability, "{:.4f}"));
            if (std::isfinite(ms.wilson_b))
                Add(s, KeyReal("WILSON_B", ms.wilson_b, "{:.2f}"));
            if (std::isfinite(ms.wilson_b) && std::isfinite(ms.wilson_b_d_low_A))
                Add(s, KeyText("WILSON_B_RANGE_A", fmt::format("{:.2f} {:.2f}", ms.wilson_b_d_low_A,
                                                                ms.wilson_b_d_high_A), true));
            // The error model in XDS's convention, so the numbers are directly comparable with a
            // CORRECT.LP. Kept in the default report because beamline monitoring scripts read them.
            Add(s, KeyReal("ERROR_MODEL_A", result.error_model_a, "{:.4f}"));
            // On stills the terms are the whole report of the error model, so a b that is zero within
            // its error says so here; on rotation ISA= says it.
            if (ms.stills && !result.error_model_isa_resolved)
                Add(s, KeyText("ERROR_MODEL_B", "undetermined"));
            else
                Add(s, KeyReal("ERROR_MODEL_B", result.error_model_b, "{:.4e}"));
            if (ms.stills)
                Add(s, KeyReal("ERROR_MODEL_C", result.error_model_c, "{:.4e}"));
            // A b that is zero within its error gives a 1/b that is the noise in b, not an I/sigma.
            Add(s, KeyText("SCALING_ITERATIONS",
                           fmt::format("{} partials, {} fulls{}", result.scaling_iterations_partials,
                                       result.scaling_iterations_fulls,
                                       result.scaling_converged ? "" : " (NOT settled)"), true));
            // The final merge only: the space-group search read its own, earlier merge, and an unsettled
            // loop there is a note for the log, not a warning about these data.
            if (!result.scaling_converged)
                Warn(doc, PathologyCode::SCALING_NOT_CONVERGED,
                     "the per-frame scales of the final merge were still moving when the scaling loop "
                     "stopped (at its cap, or because they had stopped settling - the log says which), so "
                     "everything read off this merge is read off an unsettled state");
            // No ISA on stills: there 1/b is the ceiling of one still observation under the stills
            // model, a property of the processing more than of the instrument, and read on CORRECT.LP's
            // scale it calls good serial data useless.
            if (!ms.stills) {
                // A rotation merge's ISa is judged by its bootstrap interval (ISA_LOW / ISA_HIGH); where
                // nothing was resampled (stills, b not measured, a on its clamp) by the bin fit's own test.
                const bool isa_bootstrapped = std::isfinite(result.error_model_isa_low);
                const bool isa_bounded = isa_bootstrapped && std::isfinite(result.error_model_isa_high);
                const bool isa_reported = isa_bootstrapped ? isa_bounded : result.error_model_isa_resolved;
                if (isa_reported)
                    Add(s, KeyReal("ISA", result.error_model_isa, "{:.2f}"));
                else
                    Add(s, KeyText("ISA", "undetermined"));
                if (isa_bootstrapped)
                    Add(s, KeyReal("ISA_LOW", result.error_model_isa_low, "{:.2f}"));
                if (isa_bounded)
                    Add(s, KeyReal("ISA_HIGH", result.error_model_isa_high, "{:.2f}"));
                if (isa_reported && result.error_model_isa_asymptotic > 0.0)
                    Add(s, KeyReal("ISA_ASYMPTOTIC", result.error_model_isa_asymptotic, "{:.2f}", true));
            }
            // Only when TRUE: FALSE is the ordinary case and says nothing.
            if (result.has_reference) {
                Add(s, KeyBool("REFERENCE_DATA_USED", true));
                if (!result.reference_operator.empty())
                    Add(s, KeyText("REFERENCE_OPERATOR", result.reference_operator));
                if (std::isfinite(result.reference_cc))
                    Add(s, KeyReal("REFERENCE_CC", result.reference_cc, "{:.3f}"));
                if (std::isfinite(result.reference_matched_fraction))
                    Add(s, KeyReal("REFERENCE_MATCHED_FRACTION", result.reference_matched_fraction, "{:.3f}"));
                Add(s, KeyBool("REFERENCE_FREE_FLAGS_INHERITED", result.reference_free_flags_inherited));
            } else
                Add(s, KeyBool("REFERENCE_DATA_USED", false, true));

            const double signal_limit = fitted_resolution.value_or(
                    finest_supported > 0.0 ? finest_supported : o.d_min);
            completeness_fit = CompletenessTo(ms, signal_limit);
            // Worth PRINTING twice only when the two ranges are actually different. On a
            // detector-limited crystal every shell still carries signal, so the range where the
            // signal is IS the written range, and "82.4 % to 1.22 A; 82.4 % over the full written
            // range" says one thing twice. The warning below is a different question and must
            // still fire on a thin data set whose signal reaches the edge of what was written.
            completeness_narrower = completeness_fit.measured && signal_limit > o.d_min + 1e-3;

            Add(s, Blank());
            if (!fit_suppressed.empty())
                Add(s, Prose(fmt::format(
                        " No FITTED_RESOLUTION is given: {}.\n"
                        " INCLUDE_RESOLUTION_RANGE says what was WRITTEN, and the shell table below says\n"
                        " where the signal actually stops.", fit_suppressed)));
            else if (fitted_resolution)
                Add(s, Prose(fmt::format(
                        " INCLUDE_RESOLUTION_RANGE is the range the reflections were WRITTEN to;"
                        " FITTED_RESOLUTION\n is where the CC1/2 fall-off crosses {:.2f}, and is the number"
                        " to quote. The data are kept\n one shell past it on purpose: an included shell can"
                        " still be downweighted by refinement,\n while a truncated one cannot be put back."
                        " It is read off the standard CC1/2 of the shell table; the\n cut itself weights"
                        " each reflection by the scale of the frames it was measured on, so a weak\n stretch"
                        " of the sweep does not drag it in (FITTED_RESOLUTION_INTERNAL).",
                        cc_target)));
            if (completeness_narrower && o.possible_unique_reflections > 0)
                Add(s, Prose(fmt::format(
                        " COMPLETENESS is over that whole written range. Within the fitted resolution it is\n"
                        " {:.1f}% to {:.2f} A - the lower overall figure is the generous cut diluting the\n"
                        " denominator with reciprocal space the detector only reaches in its corners.",
                        completeness_fit.percent, completeness_fit.d_min)));
            if (std::isfinite(o.cc_anom) && experiment.IsElectronSource())
                Add(s, Prose(" These are electron data: electrons scatter with no anomalous term, so CC_ANOM and\n"
                             " SIGANO measure the dynamical scattering that breaks Friedel's law, not a signal to\n"
                             " phase on."));
            if (std::isfinite(o.cc_anom))
                Add(s, ProseDefaultOnly(
                        " CC_ANOM is the anomalous difference measured twice and correlated between the two\n"
                        " halves; it is what says whether there is a signal to phase on. A negative value is\n"
                        " a measurement, not an error. XDS's `Anomal Corr` is NOT this quantity."));

            Add(s, Prose(" CC_ANOM is the anomalous difference measured twice - I(+)-I(-) from one half of the\n"
                         " observations against the same difference from the other half - and correlated over the\n"
                         " acentric pairs where both hands fall in both halves. It is what says whether there is\n"
                         " an anomalous signal to phase on, and unlike SIGANO it is not a ratio against the error\n"
                         " model, so an optimistic sigma cannot inflate it. On rotation data the halves keep each\n"
                         " Friedel pair (h and -h of one sweep, recorded about 180 deg apart with an error they\n"
                         " share) together, so it can differ from AIMLESS's CCanom, which splits single\n"
                         " observations; where no pair has two such groups (a single P1 sweep) the observations\n"
                         " are split one at a time instead. XDS's CORRECT.LP has a column named `Anomal Corr`\n"
                         " which is NOT this quantity, so the two are not comparable.\n"
                         " CC_ANOM_PAIRS is the number of pairs behind it. ANOM_MEASURABILITY is phenix.xtriage's\n"
                         " measurability: the fraction of the acentric pairs measured in both hands with\n"
                         " |I(+)-I(-)| at 3 sigma and each hand at I/sigma 3, over the written range.\n"
                         " A value near zero does not exclude a signal: a single heavy atom can stand out in a\n"
                         " model-phased anomalous map while the correlation of the noisy differences stays\n"
                         " small, which is why the summary decides on the map where a model was placed. Where no\n"
                         " pair could be split in both hands the quantity does not exist: the key is then absent\n"
                         " here and the column is a dash in the table below, which is not the same claim as a\n"
                         " signal measured to be zero.\n\n"
                         + std::string(ms.stills
                            ? " ERROR_MODEL_A / ERROR_MODEL_B / ERROR_MODEL_C are the stills error model in XDS's\n"
                              " convention, sigma^2 = a*(sigma0^2 + b*I^2 + c*((1-p)/p)^2*I^2), with p the partiality\n"
                              " of the observation: b is the systematic error of a fully recorded still, c the added\n"
                              " error of a partial one. No ISa is given: 1/sqrt(a*b) here is the I/sigma ceiling of\n"
                              " a single still observation under the stills model, not what CORRECT.LP's ISa\n"
                              " measures; R_SPLIT, CC_HALF and CC_STAR are the numbers to quote."
                            : " ERROR_MODEL_A / ERROR_MODEL_B are in XDS's convention, sigma^2 = a*(sigma0^2 + b*I^2),\n"
                              " so ISA = 1/sqrt(a*b) means what CORRECT.LP's ISa means. ISA_LOW / ISA_HIGH are its 95%\n"
                              " interval from a bootstrap over the reflections; ISA= undetermined with ISA_LOW alone says\n"
                              " b is zero within that interval, so only ISa >= ISA_LOW is measured. ISA_ASYMPTOTIC, where\n"
                              " present, is the strong-reflection tier only."), true));

            {
                std::ostringstream shells;
                shells << ms;
                Add(s, Blank());
                Add(s, Prose(shells.str()));
            }

            // The reference-range table (--report-resolution): the same kept reflections binned over
            // a range given from outside, so the run can be read against another program's table at
            // that program's range without having been RUN at it - which moves the cut, the symmetry
            // decision and everything after them. Nothing past the run's own limit is in it: those
            // shells are empty by the run's decision, REFRES_COMPLETENESS counts their reflections as
            // missing, and REFRES_SHELLS_PAST_LIMIT says how many there are, so a consumer can tell
            // "not merged" from a measured zero.
            if (result.reference_merge_statistics) {
                const auto &rs = *result.reference_merge_statistics;
                const auto &ro = rs.overall;
                const auto range = experiment.GetScalingSettings().GetReportResolutionRange_A();
                const double d_max_req = range ? range->d_max : rs.shells.front().d_max;
                const double d_min_req = range ? range->d_min : rs.shells.back().d_min;
                int past = 0;
                for (const auto &sh : rs.shells)
                    if (sh.d_max <= o.d_min)
                        ++past;
                Add(s, Blank());
                Add(s, KeyText("REFRES_RANGE", fmt::format(
                        "{} {:.3f}", std::isfinite(d_max_req) ? fmt::format("{:.3f}", d_max_req) : "INF",
                        d_min_req)));
                if (ro.d_min > 0.0f)
                    Add(s, KeyText("REFRES_MEASURED_RANGE", fmt::format("{:.3f} {:.3f}", ro.d_max, ro.d_min)));
                Add(s, KeyInt("REFRES_SHELLS_PAST_LIMIT", past));
                Add(s, KeyInt("REFRES_UNIQUE_REFLECTIONS", ro.unique_reflections));
                Add(s, KeyInt("REFRES_TOTAL_OBSERVATIONS", ro.total_observations));
                if (ro.possible_unique_reflections > 0)
                    Add(s, KeyReal("REFRES_COMPLETENESS",
                                   100.0 * ro.unique_reflections / ro.possible_unique_reflections, "{:.1f}"));
                if (ro.unique_reflections > 0) {
                    Add(s, KeyReal("REFRES_MULTIPLICITY",
                                   static_cast<double>(ro.total_observations) / ro.unique_reflections, "{:.2f}"));
                    Add(s, KeyReal("REFRES_I_OVER_SIGMA", ro.mean_i_over_sigma, "{:.2f}"));
                }
                if (std::isfinite(ro.r_meas))
                    Add(s, KeyReal("REFRES_R_MEAS", ro.r_meas, "{:.4f}"));
                if (std::isfinite(ro.r_meas_weighted))
                    Add(s, KeyReal("REFRES_R_MEAS_WEIGHTED", ro.r_meas_weighted, "{:.4f}"));
                if (std::isfinite(ro.cc_half))
                    Add(s, KeyReal("REFRES_CC_HALF", ro.cc_half, "{:.4f}"));
                if (std::isfinite(ro.r_split))
                    Add(s, KeyReal("REFRES_R_SPLIT", ro.r_split, "{:.4f}"));
                if (std::isfinite(ro.cc_half_split))
                    Add(s, KeyReal("REFRES_CC_HALF_SPLIT", ro.cc_half_split, "{:.4f}"));
                if (std::isfinite(ro.abs_diff_over_sigma_anomalous))
                    Add(s, KeyReal("REFRES_SIGANO", ro.abs_diff_over_sigma_anomalous, "{:.3f}"));
                if (std::isfinite(ro.cc_anom))
                    Add(s, KeyReal("REFRES_CC_ANOM", ro.cc_anom, "{:.4f}"));
                if (result.reference_isa > 0.0)
                    Add(s, KeyReal("REFRES_ISA", result.reference_isa, "{:.2f}"));
                Add(s, Blank());
                Add(s, Prose(fmt::format(
                        " REFRES_* is the same merged data binned over REFRES_RANGE, the reference range given\n"
                        " with --report-resolution, so it can be read against another program's table at that\n"
                        " program's range; nothing was processed differently for it. It holds only what the run\n"
                        " kept: {}{}",
                        past > 0
                            ? fmt::format("the run's own limit is {:.2f} A (INCLUDE_RESOLUTION_RANGE), the {} shell{}\n"
                                          " finer than it hold{} nothing because the run judged them to carry no signal and did\n"
                                          " not merge them, REFRES_COMPLETENESS counts their reflections as missing, and every\n"
                                          " other REFRES_ number is over the shells the run reached.",
                                          o.d_min, past, past == 1 ? "" : "s", past == 1 ? "s" : "")
                            : std::string("the range lies within the run's own, so this is a subset of the table\n"
                                          " above."),
                        result.reference_isa > 0.0
                            ? "\n REFRES_ISA is the error model refitted on the reflections of this table alone, in\n"
                              " XDS's convention."
                            : "")));
                Add(s, Prose(ReferenceShellTable(rs, o.d_min)));
            }

            // The same merge counted with Friedel's law OFF, from the Bijvoet split the merge always
            // keeps. Both tables come out of ONE run: the intensities, the scaling, the error model
            // and every decision above are the Friedel-merged ones in either mode, and -A chooses
            // only which of the two a reader is asking for (FRIEDELS_LAW). This is the table to read
            // an anomalous CORRECT.LP against - XDS with FRIEDEL'S_LAW=FALSE counts its uniques,
            // multiplicity, completeness, R_meas and CC1/2 per hand, and the table above does not.
            if (ms.per_hand.measured) {
                Add(s, Blank());
                AddPerHandKeys(s, ms.per_hand, "ANOM_");
                if (result.reference_merge_statistics && result.reference_merge_statistics->per_hand.measured)
                    AddPerHandKeys(s, result.reference_merge_statistics->per_hand, "ANOM_REFRES_");
                Add(s, Blank());
                Add(s, Prose(
                        " ANOM_* is this same merge counted with Friedel's law OFF: an acentric reflection is\n"
                        " two reflections, one per Bijvoet hand, and a centric is one. Nothing was processed\n"
                        " differently for it and no reflection moved - it is a second way of counting one\n"
                        " merge, the way an anomalous XDS run counts. ANOM_REFRES_* is the same over the\n"
                        " --report-resolution range. FRIEDELS_LAW says which table was asked for (-A), not\n"
                        " how the data were merged: every decision is taken with the mates merged either way."));
                Add(s, Prose(PerHandShellTable(ms.per_hand)));
            }

            // A merge with no signal in it. Neither of these is caught anywhere else: CC1/2 near zero
            // beside a healthy I/sigma is the signature of observations of DIFFERENT reflections being
            // averaged together (mixed indexing hands, a wrong point group), and a rejection count
            // above the kept count is a scaling that threw the data away. Both leave every other
            // number in this section looking ordinary.
            const bool no_correlation = std::isfinite(o.cc_half) && o.cc_half < 0.5
                                        && std::isfinite(o.mean_i_over_sigma) && o.mean_i_over_sigma > 3.0;
            // And a merge whose half-sets anti-correlate, whatever I/sigma says: there is no signal in it.
            // Measured on a rotation run about an axis the crystal did not turn about (a file reporting only
            // spurious turning axes): the few frames that indexed as stills gave the right cell, the sweep was
            // integrated from it, and the merge came out at CC1/2 -0.02, I/sigma 1.4. Pure noise lands on
            // either side of zero, so this catches half of such merges; a merge with any signal is never below.
            const bool no_signal = std::isfinite(o.cc_half) && o.cc_half < 0.0;
            const bool over_rejected = ms.n_observations_rejected > o.total_observations;
            if (no_correlation || no_signal || over_rejected) {
                unusable_merge = true;
                const std::string why = no_correlation
                        ? fmt::format("CC1/2 is {:.3f} while I/sigma is {:.1f} - the observations correlate"
                                      " with each other far worse than their own errors allow, which means"
                                      " reflections that are not equivalent were averaged together",
                                      o.cc_half, o.mean_i_over_sigma)
                        : no_signal
                        ? fmt::format("CC1/2 is {:.3f} - observations of one reflection agree no better than"
                                      " chance, so the merge holds no signal. Where few validation frames"
                                      " indexed, the leading suspicion is a rotation (axis or step) in the file"
                                      " that does not describe the frames", o.cc_half)
                        : fmt::format("{} observations were rejected against {} kept - scaling threw away"
                                      " more than it merged", ms.n_observations_rejected,
                                      o.total_observations);
                Warn(doc, PathologyCode::UNUSABLE_MERGE,
                     "These merged data are not usable as they stand: " + why
                     + ". The written reflection files carry the same problem, and refinement against "
                       "them is meaningless until the cause is established");
            }
            // Completeness measured where the signal is, not over the generous cut - so a
            // corner-limited detector on good data does not fire it and a genuinely thin dataset does.
            constexpr double MIN_COMPLETENESS_PERCENT = 80.0;
            if (completeness_fit.measured && completeness_fit.percent < MIN_COMPLETENESS_PERCENT)
                Warn(doc, PathologyCode::LOW_COMPLETENESS, fmt::format(
                        "Only {:.1f}% of the unique reflections to {:.2f} A were measured - the merge is "
                        "missing a large part of reciprocal space, which no amount of multiplicity in what "
                        "was measured makes up for. A wider sweep, or a second one about a different "
                        "axis, is what fills the gap", completeness_fit.percent, completeness_fit.d_min));
            if (!fit_suppressed.empty() && !unusable_merge)
                Warn(doc, PathologyCode::RESOLUTION_FIT,
                     "No resolution could be fitted: " + fit_suppressed
                     + ". The shell table, not a single number, says where the signal stops");
        }
        doc.sections.push_back(std::move(s));
    }

    // -------------------------------------------------------- 4. DIAGNOSTICS
    {
        ReportSection s;
        s.title = "4. DIAGNOSTICS";

        // ---- higher-order contamination of the beam
        // Read off the images rather than off the merge, so it is reported whether or not anything
        // merged. Report-only: nothing downstream reads it, and no spot was treated differently for
        // it. See HarmonicContamination.h for the test and for the one thing it cannot separate a
        // contaminated beam from - a crystal whose true cell really is three times the one indexed.
        {
            const auto &hc = result.harmonic;
            if (hc.measurable) {
                Add(s, KeyEnum("HARMONIC_CONTAMINATION", hc.detected ? "TRUE" : "FALSE",
                               {"TRUE", "FALSE", "NOT_MEASURED"}));
                Add(s, KeyReal("HARMONIC_SPOT_PCT", hc.fraction, "{:.1f}"));
                Add(s, KeyReal("HARMONIC_NULL_PCT", hc.null_fraction, "{:.1f}"));
                Add(s, KeyInt("HARMONIC_SPOTS_TESTED", hc.tested, true));
                if (hc.detected)
                    Add(s, KeyReal("HARMONIC_MEAN_D", hc.mean_d_A, "{:.1f}"));
            } else {
                Add(s, KeyEnum("HARMONIC_CONTAMINATION", "NOT_MEASURED",
                               {"TRUE", "FALSE", "NOT_MEASURED"}));
            }
            Add(s, Blank());
            if (hc.detected) {
                Add(s, Prose(fmt::format(
                        " Higher-order contamination: INDICATED. Of the {} spots this run found and could\n"
                        " not put on the lattice, {:.0f}% are on that same lattice at one third of the stated\n"
                        " wavelength, against {:.1f}% for the same test at a scale no monochromator passes.\n"
                        " A Si(111) monochromator passes lambda/3 with lambda, so the crystal writes a second\n"
                        " diffraction pattern; it sits at {:.1f} A apparent resolution against {:.1f} A for the\n"
                        " indexed spots, which is where a harmonic puts it. Nothing here was excluded for it -\n"
                        " a spot on the second pattern that falls near a real reflection is integrated with it.",
                        hc.tested, hc.fraction, hc.null_fraction, hc.mean_d_A,
                        hc.mean_indexed_d_A)));
                Warn(doc, PathologyCode::HARMONIC_CONTAMINATION,
                     fmt::format("The beam carries a higher harmonic: {:.0f}% of the unindexed spots are "
                                 "lattice points at lambda/3, mostly around {:.1f} A apparent resolution",
                                 hc.fraction, hc.mean_d_A));
            }
        }

        // ---- index-2 superstructure
        // On 60 frames the probe integrates the lattice doubled along all three primitive axes and reads
        // the seven half-integer parity classes. Whether a class that is there belongs in the cell is the
        // depositor's call as much as the data's - several crystals whose accepted cell is the sub-cell
        // carry one - so where the run merged both cells (DOUBLED_CELL_*) the report names both.
        if (result.supercell) {
            const auto &sc = *result.supercell;
            Add(s, KeyText("SUPERCELL_CLASS", fmt::format("{} {} {}", sc.h, sc.k, sc.l)));
            Add(s, KeyReal("SUPERCELL_OCCUPANCY_PCT", sc.occupancy_pct, "{:.1f}"));
            Add(s, KeyReal("SUPERCELL_ROCK_PCT", sc.rock_pct, "{:.1f}"));
            Add(s, KeyReal("SUPERCELL_ROCK_SE_PCT", sc.rock_se_pct, "{:.1f}"));
            Add(s, KeyReal("SUPERCELL_I_OVER_SIGMA", sc.i_over_sigma, "{:.2f}"));
            Add(s, KeyText("SUPERCELL_DOUBLED_CELL", CellString(sc.doubled_cell)));
            const bool possible = SupercellPossible(sc);
            Add(s, KeyBool("SUPERCELL_POSSIBLE", possible));
            const bool domains = result.leftover_lattices && DomainIntensityPct(*result.leftover_lattices) >= 5.0;
            if (possible)
                Warn(doc, PathologyCode::SUPERCELL_POSSIBLE,
                     fmt::format("Check the cell: half-integer reflections of parity {} {} {} carry Bragg-like intensity "
                                 "({:.0f}% of the lattice's, rocking part {:.1f}%), so the true cell may be twice as "
                                 "large - or the crystal's two halves are nearly alike and either cell describes it{}. {}",
                                 sc.h, sc.k, sc.l, sc.occupancy_pct, sc.rock_pct,
                                 domains ? ", or spots of the further lattice domains found land on those positions" : "",
                                 result.doubled_cell && !result.doubled_cell->other_suffix.empty()
                                 ? fmt::format("Both cells were merged; the other one is in {}.mtz - compare them in refinement",
                                               output_prefix + result.doubled_cell->other_suffix)
                                 : fmt::format("The doubled cell {:.2f} {:.2f} {:.2f} {:.2f} {:.2f} {:.2f} was not merged",
                                               sc.doubled_cell.a, sc.doubled_cell.b, sc.doubled_cell.c,
                                               sc.doubled_cell.alpha, sc.doubled_cell.beta, sc.doubled_cell.gamma)));
            if (result.doubled_cell) {
                const auto &h = *result.doubled_cell;
                Add(s, KeyBool("DOUBLED_CELL_ADOPTED", h.adopted));
                Add(s, KeyEnum("DOUBLED_CELL_RISE_READ_ON", h.rise_on_merge ? "MERGE" : "PROBE", {"PROBE", "MERGE"}));
                Add(s, KeyText("DOUBLED_CELL_DECISION", h.decision));
                // Where the doubled cell was merged (ProcessResult::DoubledCell::other_suffix).
                if (!h.other_suffix.empty()) {
                    Add(s, KeyText("DOUBLED_CELL_OTHER_FILE", output_prefix + h.other_suffix + ".mtz"));
                    Add(s, KeyText("DOUBLED_CELL_OTHER_CELL", CellString(h.other_cell)));
                    Add(s, KeyText("DOUBLED_CELL_OTHER_SPACE_GROUP", h.other_space_group));
                    Add(s, KeyReal("DOUBLED_CELL_OTHER_D_MIN", h.other_d_min_A, "{:.2f}"));
                    Add(s, KeyReal("DOUBLED_CELL_OTHER_CC_HALF", h.other_cc_half, "{:.4f}"));
                    if (std::isfinite(h.other_r_free))
                        Add(s, KeyReal("DOUBLED_CELL_OTHER_R_FREE", h.other_r_free, "{:.4f}"));
                }
            }
            Add(s, Blank());
            Add(s, Prose(
                    " SUPERCELL_CLASS is the half-integer class (parity of h, k, l in the primitive cell of the\n"
                    " lattice) with the most intensity over 20-3 A, read on 60 frames. OCCUPANCY is its mean\n"
                    " intensity against the lattice's own reflections; ROCK is the part of it that follows the\n"
                    " partiality the way a Bragg reflection does, on the same scale. A class near zero on both is\n"
                    " empty. One that is occupied and rocks holds reflections of an index-2 superstructure the\n"
                    " lattice does not index, and they are not integrated in this cell. An occupied class that\n"
                    " does not rock is diffuse or disordered intensity rather than Bragg reflections.\n"
                    " SUPERCELL_POSSIBLE is TRUE, and a warning to check, where the class rocks or stands clear\n"
                    " of the six other classes out to the limit.\n"
                    " It says the doubled cell is there in the data, not that it is the cell to refine in: a\n"
                    " crystal whose two halves are nearly alike (a pseudo-translation) is described in either,\n"
                    " and spots of further lattice domains can also land on the half-integer positions."));
            Add(s, Blank());
        } else if (rotation) {
            // No probe: a run that read no images (--mode scale) or had no frames to probe on.
            Add(s, KeyEnum("SUPERCELL_POSSIBLE", "NOT_MEASURED", {"TRUE", "FALSE", "NOT_MEASURED"}));
            Add(s, Blank());
        }

        // ---- further lattices
        // Report only: what the spots the crystal's lattice leaves over index to (rotation, measured once
        // the first pass has its lattice). Nothing downstream uses it.
        if (result.leftover_lattices) {
            const auto &c = *result.leftover_lattices;
            Add(s, KeyReal("MAIN_LATTICE_SPOTS_PCT", c.primary_spots_pct, "{:.1f}"));
            Add(s, KeyReal("MAIN_LATTICE_INTENSITY_PCT", c.primary_intensity_pct, "{:.1f}"));
            Add(s, KeyInt("EXTRA_LATTICE_COUNT", static_cast<int64_t>(c.lattices.size())));
            for (size_t i = 0; i < c.lattices.size(); i++) {
                const auto &l = c.lattices[i];
                const auto key = [&](const char *what) { return fmt::format("EXTRA_LATTICE_{}_{}", i + 1, what); };
                Add(s, KeyEnum(key("KIND").c_str(), LeftoverLatticeKindName(l.kind),
                               {"DOMAIN", "TWIN_DOMAIN", "SEGMENTED", "RELATED_CELL", "FOREIGN"}));
                Add(s, KeyText(key("LATTICE").c_str(), fmt::format("{} {}", l.system, l.centering)));
                Add(s, KeyText(key("CELL").c_str(), CellString(l.cell)));
                Add(s, KeyReal(key("VOLUME_RATIO").c_str(), l.volume_ratio, "{:.3f}"));
                if (std::isfinite(l.misorientation_deg))
                    Add(s, KeyReal(key("MISORIENTATION_DEG").c_str(), l.misorientation_deg, "{:.2f}"));
                Add(s, KeyReal(key("SPOTS_PCT").c_str(), l.spots_pct, "{:.1f}"));
                Add(s, KeyReal(key("INTENSITY_PCT").c_str(), l.intensity_pct, "{:.1f}"));
                Add(s, KeyReal(key("SWEEP_CONCENTRATION").c_str(), l.sweep_concentration, "{:.2f}"));
                Add(s, KeyReal(key("Z").c_str(), l.z, "{:.1f}"));
            }
            const double second = DomainIntensityPct(c);
            const bool multiple = second >= MULTIPLE_LATTICES_INTENSITY_PCT;
            Add(s, KeyReal("EXTRA_LATTICE_INTENSITY_PCT", second, "{:.1f}"));
            Add(s, KeyBool("MULTIPLE_LATTICES", multiple));
            if (multiple) {
                const LeftoverLattice *strongest = nullptr;
                for (const auto &l : c.lattices)
                    if (CountsAsDomain(l) && (!strongest || l.intensity_pct > strongest->intensity_pct))
                        strongest = &l;
                Warn(doc, PathologyCode::MULTIPLE_LATTICES,
                     fmt::format("Further lattices of the same cell carry {:.0f}% of the spot intensity together, against "
                                 "{:.0f}% on the main one (the strongest: {}); only the main lattice is integrated. This does "
                                 "not by itself make the data worse - check the crystal, and the result",
                                 second, c.primary_intensity_pct, LeftoverLatticeLine(*strongest)));
            }
            if (result.consensus_cell && c.primary_spots_pct < FEW_SPOTS_MAIN_PCT) {
                double sharing_pct = 0.0;
                int sharing = 0;
                for (const auto &l : c.lattices)
                    if (!CountsAsDomain(l) && SharesTwoAxes(*result.consensus_cell, l.cell)) {
                        sharing_pct += l.spots_pct;
                        sharing++;
                    }
                if (sharing > 0)
                    Warn(doc, PathologyCode::LATTICE_EXPLAINS_FEW_SPOTS,
                         fmt::format("The lattice explains {:.0f}% of the non-ice spots, and {} further lattice(s) "
                                     "sharing two of its axes hold another {:.0f}% - one axis of the cell may be "
                                     "wrong (a long axis missed, or a multiple of it taken); check the cell",
                                     c.primary_spots_pct, sharing, sharing_pct));
            }
            Add(s, Blank());
            Add(s, Prose(
                    " The spots the main lattice does not take (ice left out) are indexed again, up to three\n"
                    " times; a lattice is listed when the leftover spots sit on it far more often than at a\n"
                    " displaced spindle angle (Z >= 5). Percentages are of the non-ice spots of the spread and\n"
                    " validation frames and of their summed intensity. KIND: DOMAIN - the same cell misoriented,\n"
                    " over the whole sweep (a split crystal; more than 10 deg away, a second crystal); TWIN_DOMAIN -\n"
                    " the same, turned by 180 deg (a\n"
                    " non-merohedral twin); SEGMENTED - the same cell, but SWEEP_CONCENTRATION >= 0.6 of its\n"
                    " spots fall in 2 of 8 blocks of the sweep (the crystal in the beam changes); RELATED_CELL -\n"
                    " a cell an integer multiple or fraction of the main one's volume, a question about the\n"
                    " main cell (see SUPERCELL_* and the harmonic above); FOREIGN - an unrelated cell (a second\n"
                    " crystal, or a wrong main lattice). MULTIPLE_LATTICES is TRUE where DOMAIN, TWIN_DOMAIN\n"
                    " and SEGMENTED lattices together (EXTRA_LATTICE_INTENSITY_PCT) hold 10% or more of the\n"
                    " intensity. Only the main lattice is integrated. LATTICE_EXPLAINS_FEW_SPOTS is flagged where\n"
                    " the main lattice holds less than half of the spots and a listed lattice other than a domain\n"
                    " shares two of its axes: the census of a cell with one axis wrong."));
            Add(s, Blank());
        } else if (rotation) {
            // No census: a run that read no images (--mode scale) or had no lattice to take the spots of.
            Add(s, KeyEnum("MULTIPLE_LATTICES", "NOT_MEASURED", {"TRUE", "FALSE", "NOT_MEASURED"}));
            Add(s, Blank());
        }

        // ---- powder contamination
        // A crystalline phase other than the crystal, diffracting as rings among its reflections.
        // Measured in the pre-scan on every run, from the spots found there for the width and the
        // beam centre, and reported whatever it says - a user whose crystal sat in a powder should
        // be told so whether or not it cost this run anything. Only hexagonal ice has rings that can
        // be named in advance; POWDER_RINGS_A is what THIS sample showed.
        {
            const auto &pw = result.powder;
            Add(s, KeyEnum("POWDER_RINGS_DETECTED", !result.powder_measured ? "NOT_MEASURED"
                                                    : pw.rings_q_recipA.empty() ? "FALSE" : "TRUE",
                           {"TRUE", "FALSE", "NOT_MEASURED"}));
            if (!pw.rings_q_recipA.empty()) {
                Add(s, KeyInt("POWDER_RING_COUNT", static_cast<int64_t>(pw.rings_q_recipA.size())));
                Add(s, KeyReal("POWDER_SPOT_FRACTION", pw.spot_fraction, "{:.3f}"));
                Add(s, KeyInt("POWDER_ICE_RING_COUNT", static_cast<int64_t>(pw.ice_ring_count)));
                Add(s, KeyReal("POWDER_ICE_SPOT_FRACTION", pw.ice_spot_fraction, "{:.3f}"));
                Add(s, KeyReal("POWDER_NON_ICE_SPOT_FRACTION", pw.non_ice_spot_fraction, "{:.3f}"));
                if (pw.resolved_to_d_A)
                    Add(s, KeyReal("POWDER_RINGS_SEPARABLE_TO", *pw.resolved_to_d_A, "{:.2f}"));
                std::string ds;
                for (const float q : pw.rings_q_recipA)
                    ds += fmt::format("{}{:.3f}", ds.empty() ? "" : " ", 6.283185307f / q);
                Add(s, KeyText("POWDER_RINGS_A", ds));
                Add(s, KeyEnum("POWDER_EXCLUDED_FROM_INDEXING",
                               result.powder_excluded_from_indexing ? "TRUE" : "FALSE",
                               {"TRUE", "FALSE"}));
                if (result.powder_indexing_d_min_A)
                    Add(s, KeyReal("POWDER_INDEXING_D_MIN", *result.powder_indexing_d_min_A, "{:.2f}"));
                // The pre-scan's ice split is information: one ring within tolerance of one of the ice
                // lines is not ice (a crystal's own rings fall on them too). The ICE_RINGS flag is the
                // ice decision's, below (ICE_RINGS_DETECTED, or the merged intensities).
                // Rings at the crystal's own d-spacings are the same phase as the crystal (its other
                // grains, or a powder of it), and the warning says so instead of naming another phase.
                // Only where most rings match: a lattice with a long axis diffracts at nearly every d.
                // ...and only where a match means something: a cell that diffracts at most d-spacings
                // matches any ring (coverage near 1), a tiny one at a few (0.3 for a 44 A^3 cubic cell).
                const RingsOnLattice on = result.consensus_cell
                                          ? RingsOnOwnLattice(pw.rings_q_recipA, *result.consensus_cell,
                                                              result.consensus_centering.value_or('P'))
                                          : RingsOnLattice{};
                const size_t own = on.matched;
                const bool own_phase = own >= 3 && own >= pw.rings_q_recipA.size() * 0.9 && on.coverage < 0.5;
                if (result.consensus_cell) {
                    Add(s, KeyInt("POWDER_RINGS_ON_OWN_LATTICE", static_cast<int64_t>(own)));
                    Add(s, KeyReal("POWDER_RINGS_LATTICE_COVERAGE", on.coverage, "{:.2f}"));
                }
                if (pw.non_ice_spot_fraction >= RING_WARNING_SPOT_FRACTION && own_phase)
                    Warn(doc, PathologyCode::POWDER_RINGS, fmt::format(
                            "Powder rings of the crystal's own phase: {} of the {} rings lie at d-spacings this "
                            "lattice diffracts at, and they hold {:.0f}% of the spots found - more crystals of the "
                            "same phase (grains, a powder), not a different one; check the pattern. Reflections of "
                            "the crystal that fall on a ring carry its intensity too",
                            own, pw.rings_q_recipA.size(), 100.0f * pw.non_ice_spot_fraction));
                else if (pw.non_ice_spot_fraction >= RING_WARNING_SPOT_FRACTION)
                    Warn(doc, PathologyCode::POWDER_RINGS, fmt::format(
                            "Powder rings that are not ice: {} rings hold {:.0f}% of the spots found - a crystalline "
                            "phase other than the crystal and ice (a salt, microcrystals); check the pattern. "
                            "Reflections of the crystal that fall on a ring carry its intensity too",
                            pw.rings_q_recipA.size() - pw.ice_ring_count, 100.0f * pw.non_ice_spot_fraction));
                Add(s, Blank());
                Add(s, Prose(fmt::format(
                        " Powder contamination: {} rings, holding {:.0f}% of the spots the pre-scan found\n"
                        " above the smooth fall-off of spot density. That is a crystalline phase other than\n"
                        " this crystal - hexagonal ice, a shower of microcrystals, a salt out of the\n"
                        " cryoprotectant - and its reflections are recorded and integrated alongside the\n"
                        " crystal's own. {}",
                        pw.rings_q_recipA.size(), 100.0f * pw.spot_fraction,
                        result.powder_excluded_from_indexing
                            ? "They were left out of indexing on this run."
                            : "Indexing did not need them left out, so nothing was excluded for them.")));
            }
            Add(s, Blank());
        }

        // ---- hexagonal ice, as the merge's ice-ring handling measured it
        const IceRejected ice_rejected = IceRejectedOf(result);
        if (result.ice_ring_score || result.ice_spot_ratio) {
            Add(s, KeyBool("ICE_RINGS_DETECTED", result.ice_rings_detected));
            if (result.ice_ring_score)
                Add(s, KeyReal("ICE_RING_SCORE", *result.ice_ring_score, "{:.2f}"));
            if (result.ice_spot_ratio)
                Add(s, KeyReal("ICE_SPOT_RATIO", *result.ice_spot_ratio, "{:.2f}"));
            if (result.ice_rings_detected)
                Add(s, KeyReal("ICE_REFLECTIONS_ON_RINGS_PCT", 100.0 * result.ice_flagged_fraction, "{:.1f}"));
            for (size_t i = 0; i < result.ice_ring_verdicts.size(); ++i) {
                const auto &z = result.ice_ring_verdicts[i];
                Add(s, KeyText(fmt::format("ICE_RING_BAND_{:02}", i + 1).c_str(),
                               fmt::format("{:.3f} {} {} {} {:+.1f} {:.2f}", z.ring_d,
                                           z.zone == -2 ? "LOW_OUTER_FLANK" : z.zone == -1 ? "LOW_FLANK" : z.zone == 0 ? "CORE"
                                           : z.zone == 1 ? "HIGH_FLANK" : "HIGH_OUTER_FLANK",
                                           z.action == IceRingAction::Reject ? "REJECT"
                                           : (z.action == IceRingAction::DownWeight ? "DOWN_WEIGHT" : "MERGE"),
                                           z.n, z.bias_z, z.var_ratio)));
            }
            if (!result.ice_ring_verdicts.empty()) {
                Add(s, KeyInt("ICE_RING_REJECTED_UNIQUE", ice_rejected.unique));
                if (ice_rejected.completeness_pct)
                    Add(s, KeyReal("ICE_RING_COMPLETENESS_LOST_PCT", *ice_rejected.completeness_pct, "{:.1f}"));
            }
            Add(s, Blank());
            Add(s, Prose(result.ice_rings_detected
                    ? fmt::format(" Ice rings: DETECTED. The {:.1f}% of the integrated reflections that lie on the\n"
                                  " hexagonal-ice rings were left out of scaling. {}",
                                  100.0 * result.ice_flagged_fraction,
                                  result.ice_ring_verdicts.empty()
                                      ? "They were kept in the merge."
                                      : "Each ring's core and flanks were then merged, down-weighted or\n"
                                        " rejected by their own agreement with the reflections beside them (ICE_RING_BAND_nn:\n"
                                        " ring d, band, action, reflections, bias in sigma, variance ratio). "
                                        + IceRejectedSentence(ice_rejected))
                    : std::string(" Ice rings: none detected, so no reflection was set aside for them.")));
            if (result.ice_rings_detected)
                Warn(doc, PathologyCode::ICE_RINGS, fmt::format(
                        "Ice rings: the merge found hexagonal ice, and the {:.1f}% of the reflections on its rings were "
                        "left out of scaling - check the ice-ring shells",
                        100.0 * result.ice_flagged_fraction));
            if (ice_rejected.unique > 0)
                Warn(doc, PathologyCode::ICE_BANDS_REJECTED, fmt::format(
                        "Ice rings: {} ice-ring band(s) left out of the merge, {} unique reflections{} - "
                        "their shells are incomplete in the merged file",
                        ice_rejected.bands, ice_rejected.unique,
                        ice_rejected.completeness_pct
                            ? fmt::format(" ({:.1f}% of the completeness)", *ice_rejected.completeness_pct) : ""));
            Add(s, Prose(" ICE_RING_SCORE is the strongest ice ring over the smooth radial background (smooth\n"
                         " ice), ICE_SPOT_RATIO the pile-up of found spots on the ring positions against the\n"
                         " flanks beside them (ice in large crystallites); 1 is no ice on either.", true));
            Add(s, Blank());
        }
        // ---- ice as the merged intensities show it, whatever the images said
        const auto &ii = result.ice_intensity;
        if (!ii.rings.empty()) {
            Add(s, KeyReal("ICE_INTENSITY_Z", ii.contrast_z, "{:+.1f}"));
            Add(s, KeyReal("ICE_INTENSITY_BIAS_Z", ii.amplitude_z, "{:+.1f}"));
            Add(s, KeyInt("ICE_INTENSITY_RINGS", ii.n_rings));
            for (size_t i = 0; i < ii.rings.size(); ++i) {
                const auto &r = ii.rings[i];
                Add(s, KeyText(fmt::format("ICE_INTENSITY_RING_{:02}", i + 1).c_str(),
                               fmt::format("{:.3f} {} {:.2f} {:+.1f} {:.2f}", r.ring_d, r.n_core, r.ratio, r.z, r.ratio_flank)));
            }
            Add(s, Blank());
            // The ring whose core stands furthest from its flanks, in standard errors.
            const auto strongest = std::max_element(ii.rings.begin(), ii.rings.end(),
                                                    [](const IceRingIntensityRing &a, const IceRingIntensityRing &b) {
                                                        return std::fabs(a.z - a.z_flank) < std::fabs(b.z - b.z_flank); });
            const bool above = strongest->ratio > strongest->ratio_flank;
            Add(s, Prose(ii.Detected()
                    ? fmt::format(" Ice in the intensities: DETECTED. The merged reflections on the hexagonal-ice rings\n"
                                  " stand {} the reflections beside them in resolution as a ring would, {:.1f} sigma\n"
                                  " over {} rings (the strongest, {:.2f} A: core {:.2f}, flanks {:.2f} of the Wilson line).{}",
                                  above ? "above" : "below", std::fabs(ii.contrast_z), ii.n_rings, strongest->ring_d,
                                  strongest->ratio, strongest->ratio_flank,
                                  result.ice_rings_detected
                                      ? " The ring handling above has treated what it could."
                                      : " The images' radial profile and spots showed no ring, so nothing was set\n"
                                        " aside for it: check the ice-ring shells.")
                    : fmt::format(" Ice in the intensities: no ring system. The ring cores stand {:+.1f} sigma from the\n"
                                  " reflections beside them over {} rings, inside the 5 sigma a ring system would show.",
                                  ii.contrast_z, ii.n_rings)));
            Add(s, Prose(" ICE_INTENSITY_RING_nn: ring d (A), merged reflections in its core, their mean intensity\n"
                         " over a Wilson line fitted to the off-ring reflections within 0.15 A^-1 of the ring, that\n"
                         " excess in standard errors, and the same mean over the ring's flanks. ICE_INTENSITY_Z fits\n"
                         " core against flanks over all rings as one hexagonal-ice ring system (a ring is narrower\n"
                         " than the flank offset; a broad feature of the Wilson plot moves both alike), in sigma;\n"
                         " ICE_INTENSITY_BIAS_Z fits the cores against the line, the size of the bias.", true));
            const bool ice_warned = std::any_of(doc.warnings.begin(), doc.warnings.end(),
                                                [](const ReportWarning &w) { return w.code == std::string(PathologyCode::ICE_RINGS); });
            if (ii.Detected() && !ice_warned)
                Warn(doc, PathologyCode::ICE_RINGS, fmt::format(
                        "Ice rings: the merged intensities on the hexagonal-ice rings stand {} their neighbours as a ring "
                        "would ({:.1f} sigma; at {:.2f} A the core is {:.2f} and the flanks {:.2f} of the Wilson line) "
                        "although the images showed no ring - check the ice-ring shells", above ? "above" : "below",
                        std::fabs(ii.contrast_z), strongest->ring_d, strongest->ratio, strongest->ratio_flank));
            Add(s, Blank());
        }

        // ---- overloads and overlapping spots: two ways the detector or the pattern took reflections
        //      the crystal gave, each with what to change at the next collection
        // Each share is a count over the set it was counted on. A rotation merge leaves its overloaded
        // reflections out, and counts them over the reflections it was given. A still keeps its own as a
        // lower bound, counted by the integrator (overloads_kept) over the reflections it predicted - the
        // merge's count is of another set and would put the kept share over the wrong denominator.
        if (rotation && result.integrated_reflections > 0) {
            const double pct = 100.0 * result.overloaded_reflections / result.integrated_reflections;
            const double pct_low = result.integrated_reflections_low_res > 0
                    ? 100.0 * result.overloaded_reflections_low_res / result.integrated_reflections_low_res : 0.0;
            Add(s, KeyInt("OVERLOADED_REFLECTIONS", result.overloaded_reflections));
            Add(s, KeyReal("OVERLOADED_REFLECTIONS_PCT", pct, "{:.3f}"));
            Add(s, KeyReal("OVERLOADED_REFLECTIONS_LOW_RES_PCT", pct_low, "{:.3f}"));
            overload_row = fmt::format("{:.3f}% of the integrated reflections, {:.3f}% of those coarser than {:.0f} A",
                                       pct, pct_low, OVERLOAD_LOW_RES_A);
            if (pct >= OVERLOAD_WARNING_PCT || pct_low >= OVERLOAD_LOW_RES_WARNING_PCT)
                Warn(doc, PathologyCode::OVERLOADS, fmt::format(
                        "Overloads: {} integrated reflections ({:.3f}%; {:.2f}% of those coarser than {:.0f} A) held "
                        "a saturated pixel and are not measurements - the merge leaves them out, and they are the "
                        "strongest reflections the crystal gave. Attenuate the beam or shorten the exposure (or "
                        "collect a second, attenuated low-resolution sweep)",
                        result.overloaded_reflections, pct, pct_low, OVERLOAD_LOW_RES_A));
        }
        if (!rotation && result.overloads_kept > 0 && result.predicted_reflections > 0) {
            const double pct = 100.0 * static_cast<double>(result.overloads_kept)
                               / static_cast<double>(result.predicted_reflections);
            Add(s, KeyInt("OVERLOADED_REFLECTIONS_KEPT", static_cast<int64_t>(result.overloads_kept)));
            Add(s, KeyReal("OVERLOADED_REFLECTIONS_KEPT_PCT", pct, "{:.3f}"));
            overload_row = fmt::format("{:.3f}% of the predicted reflections, kept as a lower bound", pct);
            if (pct >= OVERLOAD_WARNING_PCT)
                Warn(doc, PathologyCode::OVERLOADS, fmt::format(
                        "Overloads: {} integrated reflections ({:.3f}%) held a saturated pixel. Stills keep them in the "
                        "merge as a lower bound, so the strongest reflections may read low. Attenuate the beam to "
                        "measure them", result.overloads_kept, pct));
        }
        if (result.predicted_reflections > 0
            && experiment.GetBraggIntegrationSettings().GetOverlap() != OverlapMode::Off) {
            const double pct = 100.0 * static_cast<double>(result.overlapped_reflections)
                               / static_cast<double>(result.predicted_reflections);
            const double pct_major = 100.0 * static_cast<double>(result.overlapped_reflections_major)
                                     / static_cast<double>(result.predicted_reflections);
            const double minpk = 100.0 * experiment.GetBraggIntegrationSettings().GetOverlapMinPeak();
            Add(s, KeyReal("OVERLAPPED_REFLECTIONS_PCT", pct, "{:.2f}"));
            Add(s, KeyReal("OVERLAPPED_REFLECTIONS_MAJOR_PCT", pct_major, "{:.2f}"));
            overlap_row = fmt::format("{:.2f}% of the predicted reflections share signal pixels, {:.2f}% keep under "
                                      "{:.0f}% of their profile", pct, pct_major, minpk);
            if (pct_major >= OVERLAP_WARNING_PCT)
                Warn(doc, PathologyCode::OVERLAPS, fmt::format(
                        "Overlapping spots: {:.2f}% of the predicted reflections keep less than {:.0f}% of their "
                        "profile as their own ({:.2f}% share signal pixels with a neighbour) - the shared pixels "
                        "are left out of the fit, which costs precision. Move the detector back, slice the "
                        "rotation finer or use a smaller beam", pct_major, minpk, pct));
        }
        if (result.integrated_reflections > 0 || result.predicted_reflections > 0) {
            Add(s, Blank());
            Add(s, Prose(rotation
                    ? " OVERLOADED_REFLECTIONS counts the integrated reflections (every frame's partial) with a\n"
                      " saturated pixel in the signal disk, OVERLOADED_REFLECTIONS_LOW_RES_PCT their share among\n"
                      " those coarser than 4 A, where they concentrate. OVERLAPPED_REFLECTIONS_PCT is the share\n"
                      " of the predicted reflections whose signal disk a nearer neighbour takes pixels from,\n"
                      " OVERLAPPED_REFLECTIONS_MAJOR_PCT the share left with less than --overlap-minpk of it."
                    : " OVERLOADED_REFLECTIONS_KEPT counts the integrated reflections with a saturated pixel in\n"
                      " the signal disk, kept in the merge as a lower bound, OVERLOADED_REFLECTIONS_KEPT_PCT their\n"
                      " share of the predicted reflections. OVERLAPPED_REFLECTIONS_PCT is the share of the predicted\n"
                      " reflections whose signal disk a nearer neighbour takes pixels from,\n"
                      " OVERLAPPED_REFLECTIONS_MAJOR_PCT the share left with less than --overlap-minpk of it."));
            Add(s, Blank());
        }

        // ---- translational pseudo-symmetry
        // Printed immediately before the twinning block, and in the same section, because the two
        // interact: a pseudo-translation that is not a half-integer vector biases <|L|> upwards and
        // so, left unstated, silently overrules the twin verdict below. They are deliberately NOT
        // combined into one statistic - measured over a corpus of merged datasets the correlation
        // between the Patterson peak and <I^2>/<I>^2 is 0.03, and the second moment in this pipeline
        // runs above 2.0 for unrelated reasons.
        if (merged) {
            const auto &t = result.tncs;
            if (!t.measurable) {
                Add(s, KeyEnum("TNCS_DETECTED", "NOT_MEASURED",
                               {"TRUE", "POSSIBLE", "FALSE", "INCONCLUSIVE", "NOT_MEASURED"}));
                Add(s, Blank());
                Add(s, Prose(fmt::format(
                        " Translational pseudo-symmetry: NOT MEASURED{}{}. A refusal is not a\n"
                        " statement that this crystal has none - the question was not answered.",
                        t.refusal.empty() ? "" : " - ", t.refusal)));
            } else {
                Add(s, KeyEnum("TNCS_DETECTED",
                               t.detected                ? "TRUE"
                               : t.suspected             ? "POSSIBLE"
                               : t.modulation_measured   ? "FALSE"
                                                         : "INCONCLUSIVE",
                               {"TRUE", "POSSIBLE", "FALSE", "INCONCLUSIVE", "NOT_MEASURED"}));
                // A different finding from a pseudo-symmetry, and reported as one: the data are
                // EXACTLY invariant under these, so the centring or the cell is wrong rather than the
                // molecules being packed unusually.
                for (size_t i = 0; i < t.undeclared_lattice_translations.size(); ++i) {
                    const auto &v = t.undeclared_lattice_translations[i];
                    Add(s, KeyText("UNDECLARED_LATTICE_TRANSLATION",
                                   fmt::format("{:.3f} {:.3f} {:.3f}", v[0], v[1], v[2])));
                    if (i < t.undeclared_lattice_translation_pct.size())
                        Add(s, KeyReal("UNDECLARED_LATTICE_TRANSLATION_PCT", t.undeclared_lattice_translation_pct[i],
                                       "{:.1f}"));
                }
                // The first one, at the height it was found at: a lattice translation where the Patterson
                // there is close to the origin's, a very strong pseudo-translation below that.
                const bool undeclared = !t.undeclared_lattice_translations.empty();
                const double undeclared_pct = t.undeclared_lattice_translation_pct.empty()
                                              ? 100.0 : t.undeclared_lattice_translation_pct.front();
                const bool lattice_translation = undeclared && undeclared_pct >= LATTICE_TRANSLATION_WORDING_PCT;
                // The contrast the detection stands on: along the vector, or over its images.
                const double tncs_modulation = t.detected_on_averaged_classes ? t.modulation_averaged : t.modulation;
                const std::string tncs_handled = TncsHandledByModel(result);
                Add(s, KeyReal("TNCS_PATTERSON_PEAK_PCT", t.peak_percent, "{:.1f}"));
                Add(s, KeyReal("TNCS_PATTERSON_PEAK_Z", t.peak_z, "{:.1f}"));
                Add(s, KeyText("TNCS_PATTERSON_NULL_PCT",
                               fmt::format("{:.1f} +- {:.2f}", t.null_mean, t.null_sd)));
                if (t.modulation_measured) {
                    Add(s, KeyText("TNCS_VECTOR",
                                   fmt::format("{:.3f} {:.3f} {:.3f}", t.vector_frac[0],
                                               t.vector_frac[1], t.vector_frac[2])));
                    Add(s, KeyReal("TNCS_VECTOR_LENGTH", t.vector_length_A, "{:.1f}"));
                    Add(s, KeyReal("TNCS_MODULATION_DEPTH_PCT", t.modulation_depth_percent, "{:.1f}"));
                    Add(s, KeyReal("TNCS_CORRELATION", t.correlation, "{:.3f}"));
                    Add(s, KeyText("TNCS_CORRELATION_NULL",
                                   fmt::format("{:.3f} +- {:.3f}", t.correlation_null, t.correlation_null_sd)));
                    Add(s, KeyReal("TNCS_MODULATION", t.modulation, "{:.2f}"));
                    Add(s, KeyReal("TNCS_MODULATION_NULL", t.modulation_null, "{:.2f}"));
                    Add(s, KeyBool("TNCS_MODULATES", t.modulates));
                }
                // The second test, on the classes averaged over the lattice's rotations, run only where
                // the vector's own test could not call a significant peak.
                if (t.averaged_measured) {
                    Add(s, KeyReal("TNCS_CORRELATION_AVERAGED", t.correlation_averaged, "{:.3f}"));
                    Add(s, KeyText("TNCS_CORRELATION_AVERAGED_NULL",
                                   fmt::format("{:.3f} +- {:.3f}", t.correlation_averaged_null,
                                               t.correlation_averaged_null_sd)));
                    Add(s, KeyReal("TNCS_MODULATION_AVERAGED", t.modulation_averaged, "{:.2f}"));
                    Add(s, KeyReal("TNCS_MODULATION_AVERAGED_NULL", t.modulation_averaged_null, "{:.2f}"));
                }
                if (t.detected)
                    Add(s, KeyEnum("TNCS_CLASSES", t.detected_on_averaged_classes ? "LATTICE_AVERAGED" : "VECTOR",
                                   {"VECTOR", "LATTICE_AVERAGED"}));
                // Two different claims, deliberately not merged. PSEUDO_CENTRED says the vector is a
                // rational translation of a cell that is not itself in doubt - the suppressed class is
                // weak rather than absent, and a smaller cell would contradict it. SUBLATTICE is the
                // one that says the cell may be a supercell, and only a near-extinct class earns it.
                if (t.detected && t.commensurate)
                    Add(s, KeyText("TNCS_PSEUDO_CENTRED",
                                   fmt::format("1/{}", t.commensurate_denominator)));
                if (t.detected && t.near_extinct_class)
                    Add(s, KeyEnum("TNCS_SUBLATTICE", "NEAR_EXTINCT_CLASS", {"NEAR_EXTINCT_CLASS"}));
                Add(s, KeyInt("TNCS_REFLECTIONS", t.n_reflections, true));
                Add(s, Blank());

                if (t.detected)
                    Add(s, Prose(fmt::format(
                            " Translational pseudo-symmetry: INDICATED. The native Patterson has an off-origin peak\n"
                            " at {:.1f}% of the origin at ({:.3f}, {:.3f}, {:.3f}), {:.1f} A (a modulation {:.1f}% deep\n"
                            " over all the data), and the intensities modulate {:.1f}x along it{}.{}",
                            t.peak_percent, t.vector_frac[0], t.vector_frac[1], t.vector_frac[2],
                            t.vector_length_A, t.modulation_depth_percent, tncs_modulation,
                            t.detected_on_averaged_classes
                                    ? " and its images under the lattice's rotations together (a twin law or a\n"
                                      " symmetry operator that moves the vector averages its own classes)"
                                    : "",
                            tncs_handled.empty()
                                    ? " The\n molecular-replacement program needs the vector declared: the modulation is not in the\n"
                                      " search model, and without it the search can fail on data that are otherwise good."
                                    : "\n " + tncs_handled)));
                else if (t.suspected)
                    Add(s, Prose(fmt::format(
                            " Translational pseudo-symmetry: POSSIBLE. The native Patterson has an off-origin peak at\n"
                            " {:.1f}% of the origin at ({:.3f}, {:.3f}, {:.3f}), the size molecular replacement corrects\n"
                            " for, but these data cannot establish it: only {} reflections lie in the 20-5 A band,\n"
                            " whose noise floor is {:.1f} +- {:.2f}% (z = {:.1f}), and the modulation along the vector\n"
                            " is not significant.{}",
                            t.peak_percent, t.peak_frac[0], t.peak_frac[1], t.peak_frac[2], t.n_reflections,
                            t.null_mean, t.null_sd, t.peak_z,
                            tncs_handled.empty()
                                    ? " Declare it to molecular replacement if the search fails without it."
                                    : "\n " + tncs_handled)));
                else if (t.modulates)
                    Add(s, Prose(fmt::format(
                            " Translational pseudo-symmetry: no indication. The vector ({:.3f}, {:.3f}, {:.3f}) modulates\n"
                            " the intensities, but the Patterson at it is {:.1f}% of the origin in the 20-5 A band and\n"
                            " the modulation {:.1f}% deep over all the data - below the fifth at which molecular\n"
                            " replacement corrects for a pseudo-translation, and the size two rotated copies alike at\n"
                            " low resolution give.",
                            t.vector_frac[0], t.vector_frac[1], t.vector_frac[2], t.peak_percent,
                            t.modulation_depth_percent)));
                else if (t.modulation_measured)
                    Add(s, Prose(fmt::format(
                            " Translational pseudo-symmetry: no indication. The largest off-origin Patterson peak is\n"
                            " {:.1f}% of the origin, against a permutation null of {:.1f} +- {:.2f}% for these data.",
                            t.peak_percent, t.null_mean, t.null_sd)));
                else
                    Add(s, Prose(fmt::format(
                            " Translational pseudo-symmetry: INCONCLUSIVE. The Patterson was measured ({:.1f}% of the\n"
                            " origin, z = {:.1f}) but too few acentric reflections remain to test whether that vector\n"
                            " modulates the intensities, so only half the evidence exists. This is not a statement\n"
                            " that the crystal has no pseudo-symmetry.",
                            t.peak_percent, t.peak_z)));

                if (t.detected && t.near_extinct_class)
                    Add(s, ProseDefaultOnly(
                            "\n The class this translation suppresses is not weak but very nearly EXTINCT, which is what\n"
                            " a lattice translation of a smaller cell looks like when it is measured in a larger one.\n"
                            " The reported cell is therefore a supercell candidate rather than a settled result,\n"
                            " and the rival hypothesis is a cell with this translation as a lattice vector."));

                if (lattice_translation) {
                    const auto &v = t.undeclared_lattice_translations.front();
                    Add(s, ProseDefaultOnly(fmt::format(
                            "\n The merged data are invariant under ({:.3f}, {:.3f}, {:.3f}) - the Patterson there is\n"
                            " {:.0f}% of the origin - which the space group in use does not declare. A translation the\n"
                            " data are invariant under is a lattice vector by definition, so it is the centring or the\n"
                            " cell that is wrong, not the packing. The pseudo-symmetry search continues underneath it,\n"
                            " so the numbers above still describe the crystal and not the missing centring.",
                            v[0], v[1], v[2], undeclared_pct)));
                } else if (undeclared) {
                    const auto &v = t.undeclared_lattice_translations.front();
                    Add(s, ProseDefaultOnly(fmt::format(
                            "\n The Patterson at ({:.3f}, {:.3f}, {:.3f}) is {:.0f}% of the origin: short of the ~100%\n"
                            " of a lattice translation, far above the ordinary pseudo-translation, so the class it\n"
                            " suppresses is nearly empty over 20-5 A. Either the cell is a supercell of one with this\n"
                            " vector as a lattice translation, or the crystal has a very strong pseudo-translation,\n"
                            " which molecular replacement needs declared; refinement in this cell tells them apart.\n"
                            " The pseudo-symmetry numbers above were measured underneath it.",
                            v[0], v[1], v[2], undeclared_pct)));
                }
                Add(s, Prose("\n" + TranslationalNCSToText(t), true));
                if (t.modulation_measured && !t.detected && !t.suspected)
                    Add(s, Prose(
                            "\n TNCS_DETECTED= FALSE means no pseudo-translation of the size molecular replacement\n"
                            " corrects for: a vector is called only when it is shown to modulate the intensities\n"
                            " (TNCS_MODULATES, the correlation of E^2 with cos 2 pi h.u against the same search on\n"
                            " shuffled intensities) AND its size - the Patterson peak in the 20-5 A band, or the\n"
                            " modulation's depth over all the data - reaches a fifth of the origin.", true));

                // The warning asks for the vector to be declared to a molecular-replacement search. Where a
                // model is already placed in this run that has been done, and the finding stays in the
                // summary row and above without a flag - as a noticeable anisotropy does.
                if (t.detected && tncs_handled.empty())
                    Warn(doc, PathologyCode::PSEUDO_TRANSLATION, fmt::format(
                            "Translational pseudo-symmetry: Patterson off-origin peak {:.1f}% of the origin at "
                            "({:.3f}, {:.3f}, {:.3f}), {:.1f} A, along which the intensities modulate {:.1f}x - "
                            "the molecular-replacement program needs the vector declared, or it will be searching "
                            "against a modulation it does not model",
                            t.peak_percent, t.vector_frac[0], t.vector_frac[1], t.vector_frac[2],
                            t.vector_length_A, tncs_modulation));
                else if (t.suspected && tncs_handled.empty())
                    Warn(doc, PathologyCode::PSEUDO_TRANSLATION, fmt::format(
                            "Possible translational pseudo-symmetry: Patterson off-origin peak {:.1f}% of the origin "
                            "at ({:.3f}, {:.3f}, {:.3f}), which {} reflections in the 20-5 A band cannot establish "
                            "(noise floor {:.1f} +- {:.2f}%) - declare it to molecular replacement if the search "
                            "fails without it",
                            t.peak_percent, t.peak_frac[0], t.peak_frac[1], t.peak_frac[2], t.n_reflections,
                            t.null_mean, t.null_sd));
                if (undeclared)
                    Warn(doc, PathologyCode::LATTICE_TRANSLATION, fmt::format(
                            "Check the centring and the cell: the Patterson at ({:.3f}, {:.3f}, {:.3f}) is {:.0f}% of "
                            "the origin, a translation the space group in use does not declare - {}",
                            t.undeclared_lattice_translations[0][0],
                            t.undeclared_lattice_translations[0][1],
                            t.undeclared_lattice_translations[0][2], undeclared_pct,
                            lattice_translation
                                    ? "the data are invariant under it, so the lattice centring or the unit cell is wrong"
                                    : "a lattice translation (centring or cell wrong), or a very strong pseudo-translation "
                                      "that molecular replacement needs declared; refinement in this cell tells them apart"));
                if (t.detected && t.near_extinct_class)
                    Warn(doc, PathologyCode::LATTICE_TRANSLATION, fmt::format(
                            "The pseudo-translation at {:.1f} A suppresses its phase class almost completely, so the "
                            "reported cell may be a supercell - it is not settled until the indexing has been re-examined",
                            t.vector_length_A));
            }
        }

        // ---- twinning
        if (merged && result.twinning.l_test_pairs > 0) {
            const auto &tw = result.twinning;
            Add(s, KeyBool("TWINNING_SUSPECTED", tw.twinning_suspected));
            Add(s, KeyReal("L_TEST_MEAN_ABS_L", tw.mean_abs_l, "{:.4f}"));
            // How the pseudo-symmetry above and this L-test interact, beside the number it qualifies:
            // REPAIRED when partners sharing the pseudo-translation's class were available, UNREADABLE
            // when none were and <|L|> is therefore not read in either direction.
            Add(s, KeyEnum("L_TEST_VS_TNCS",
                           tw.l_test_contaminated_by_tncs   ? "UNREADABLE"
                           : tw.l_test_tncs_step_restricted ? "REPAIRED"
                                                            : "UNAFFECTED",
                           {"UNAFFECTED", "REPAIRED", "UNREADABLE"}));
            Add(s, KeyReal("SECOND_MOMENT_I", tw.second_moment, "{:.4f}"));
            const bool abnormal = TwinStatisticsAbnormal(result);
            // One verdict (TwinningVerdictKey), the one refinement's twin decision reads too.
            Add(s, KeyEnum("TWINNING_VERDICT", TwinningVerdictKey(result),
                           {"NO_INDICATION", "INDICATED", "SYMMETRY_SUSPECT", "NO_TWIN_LAW", "NOT_READABLE"}));
            // The fraction comes from the statistic that carries the verdict, and the key beside it says
            // which. None is quoted where it cannot be measured: merged under a false operator, or from a
            // second moment a pseudo-translation inflates.
            if (tw.twin_fraction_source != TwinFractionSource::None)
                Add(s, KeyReal("ESTIMATED_TWIN_FRACTION", tw.estimated_twin_fraction, "{:.3f}"));
            Add(s, KeyEnum("ESTIMATED_TWIN_FRACTION_FROM",
                           tw.twin_fraction_source == TwinFractionSource::LTest          ? "L_TEST"
                           : tw.twin_fraction_source == TwinFractionSource::SecondMoment ? "SECOND_MOMENT"
                                                                                         : "NONE",
                           {"SECOND_MOMENT", "L_TEST", "NONE"}));
            Add(s, KeyReal("L_TEST_MEAN_L_SQUARED", tw.mean_l_squared, "{:.4f}", true));
            if (result.pre_promotion_twinning) {
                const auto &pre = *result.pre_promotion_twinning;
                Add(s, KeyReal("L_TEST_MEAN_ABS_L_BEFORE_SEARCH", pre.mean_abs_l, "{:.4f}"));
                Add(s, KeyReal("SECOND_MOMENT_I_BEFORE_SEARCH", pre.second_moment, "{:.4f}"));
                Add(s, KeyEnum("L_TEST_BEFORE_SEARCH_VS_TNCS",
                               pre.l_test_contaminated_by_tncs   ? "UNREADABLE"
                               : pre.l_test_tncs_step_restricted ? "REPAIRED"
                               : result.pre_promotion_tncs_measured ? "UNAFFECTED"
                                                                  : "NOT_MEASURED",
                               {"UNAFFECTED", "REPAIRED", "UNREADABLE", "NOT_MEASURED"}));
            }
            Add(s, Blank());
            Add(s, Prose(" Twinning: " + TwinVerdict(result) + "."));
            if (!abnormal && tw.adopted_operators_suspect)
                Add(s, Prose(fmt::format(
                        " The lattice admits no twin law for this group - but merging under a\n"
                        " false operator gives exactly this distribution, whatever the twin fraction. {} Either\n"
                        " the crystal has lower symmetry or it is a twin whose law the point group absorbed;\n"
                        " refinement belongs in a subgroup.",
                        tw.laue_class_was_chosen_by_promotion
                                ? "The class was chosen by the space-group search, so that promotion is suspect."
                                : "The space group in use is higher than these intensities support.")));
            else if (!abnormal && tw.twinning_suspected)
                Add(s, Prose(" Refinement against these data needs a twin law."));
            else if (!abnormal && tw.twin_like_without_twin_law)
                Add(s, Prose(" The lattice admits no twin law for this group, so these statistics cannot be a twin in it:\n"
                             " either the space group is too high - a twin of a subgroup whose law it absorbed, or\n"
                             " non-crystallographic symmetry taken for real - or something other than twinning\n"
                             " narrowed the intensity distribution."));
            else if (tw.l_test_contaminated_by_tncs)
                // <|L|> is the number this sentence would otherwise rest on, and on this crystal it is
                // biased by the pseudo-translation above.
                Add(s, Prose(" The L-test, normally the stronger of the two statistics, could not be read here:\n"
                             " this crystal's translational pseudo-symmetry biases <|L|> and no partner reflection\n"
                             " available to the test escapes that bias. A weaker statement than usual."));
            Add(s, Prose("\n" + TwinningAnalysisToText(tw), true));
            if (result.pre_promotion_twinning) {
                const auto &pre = *result.pre_promotion_twinning;
                Add(s, Prose(fmt::format(
                        " Before the space-group search (P1 merge{}): {}.",
                        result.pre_promotion_tncs_measured ? "" : ", not corrected for a pseudo-translation",
                        TwinningVerdictLine(pre))));
                Add(s, Prose(" The _BEFORE_SEARCH pair was measured on the merge the space-group search was given,\n"
                             " before any point group was adopted. The statistics above are computed in the Laue\n"
                             " class this run ADOPTED; where the search promoted the point group, a twin law it\n"
                             " absorbed can only show there as an operator averaging unequal intensities. These\n"
                             " numbers are not circular in that way.", true));
            }
            if (!result.twinning.twin_law_operator.empty()) {
                Add(s, KeyText("TWIN_LAW", fmt::format("{} fraction {:.2f}", result.twinning.twin_law_operator,
                                                       result.twinning.twin_law_fraction)));
                Add(s, Prose(fmt::format(" Twin law identified: operator {} at a fraction of about {:.2f} (0.5 - H of the\n"
                                         " pairs it relates, as TWIN_LAW_n reads it). The mmCIF carries it as _pdbx_reflns_twin; refine\n"
                                         " against these data in this space group with that law.",
                                         result.twinning.twin_law_operator, result.twinning.twin_law_fraction)));
            }
            if (result.twin_subgroup_merge) {
                const auto &t = *result.twin_subgroup_merge;
                Add(s, KeyText("TWIN_SUBGROUP_FILE", output_prefix + t.file_suffix + ".mtz"));
                Add(s, KeyText("TWIN_SUBGROUP_SPACE_GROUP", t.space_group));
                Add(s, KeyText("TWIN_SUBGROUP_LAW", t.twin_law));
                Add(s, KeyReal("TWIN_SUBGROUP_FRACTION", t.twin_fraction, "{:.3f}"));
                Add(s, KeyInt("TWIN_SUBGROUP_FRACTION_PAIRS", t.twin_fraction_pairs, true));
                if (!t.other_subgroups.empty()) {
                    std::string others;
                    for (const auto &o : t.other_subgroups)
                        others += (others.empty() ? "" : " | ") + o;
                    Add(s, KeyText("TWIN_SUBGROUP_ALTERNATIVES", others));
                }
                Add(s, Prose(fmt::format(
                        " Twin hypothesis: {} was adopted, but {}. A twin of {} whose law {} absorbs predicts\n"
                        " these intensities too, and a merge in {} cannot be refined against that twin. So the\n"
                        " same observations are also written merged in {} - same resolution, same free set -\n"
                        " as {}.mtz / .cif, with the twin law {} at a fraction of at least {:.2f} (from the\n"
                        " disagreement of the reflection pairs it relates, a lower bound; the mmCIF carries it\n"
                        " as _pdbx_reflns_twin). Refine against it with that twin law where the model prefers it.\n"
                        " Nothing in this report or in the answer's files depends on it.{}",
                        t.adopted_space_group, t.reason, t.space_group, t.adopted_space_group, t.space_group,
                        t.space_group, output_prefix + t.file_suffix, t.twin_law, t.twin_fraction,
                        t.other_subgroups.empty() ? std::string()
                                                  : "\n Other subgroups the search confirmed, each a twin hypothesis of\n"
                                                    " its own (re-run with -S to merge in one): see\n"
                                                    " TWIN_SUBGROUP_ALTERNATIVES.")));
            }
            for (size_t i = 0; i < result.twin_law_evidence.size(); ++i)
                Add(s, KeyText(fmt::format("TWIN_LAW_{}", i + 1).c_str(), result.twin_law_evidence[i]));
            if (result.twin_immune_zones && !result.twin_immune_zones->zones.empty()) {
                // Report-only evidence, one row per class of 2-folds of the adopted group. Not a decision:
                // the space group above was chosen without it.
                const auto &tz = *result.twin_immune_zones;
                for (size_t i = 0; i < tz.zones.size(); ++i) {
                    const auto &z = tz.zones[i];
                    Add(s, KeyText(fmt::format("TWIN_ZONE_{}", i + 1).c_str(),
                                   fmt::format("{}; n={} <|E2-1|>={:.3f}+-{:.3f} evidence={:+.1f} nats", z.operators,
                                               z.n, z.mean_abs_e2_minus_1, z.standard_error, z.evidence_nats)));
                }
                Add(s, KeyText("TWIN_ZONE_CONTROL",
                               fmt::format("n={} <|E2-1|>={:.3f}+-{:.3f}", tz.control.n,
                                           tz.control.mean_abs_e2_minus_1, tz.control.standard_error)));
                Add(s, Prose("\n" + TwinImmuneZonesToText(tz)));
            }
            if (!abnormal && tw.adopted_operators_suspect)
                Warn(doc, PathologyCode::TWINNING, fmt::format(
                        "An adopted symmetry operator relates unequal intensities (<|L|> = {:.3f} where the "
                        "lattice admits no twin law, so a genuine operator reads about 0.5 and a false one "
                        "0.375): the space group may be too high, or the crystal is a twin whose law the "
                        "point group absorbed - refine in a subgroup",
                        tw.mean_abs_l));
            else if (!abnormal && tw.twin_like_without_twin_law)
                Warn(doc, PathologyCode::TWINNING, fmt::format(
                        "The intensities read twin-like (<|L|> = {:.3f}), but the lattice admits no twin law "
                        "for this space group, so they cannot be a twin in it: the space group may be too "
                        "high (a twin of a subgroup whose law it absorbed, or non-crystallographic symmetry "
                        "taken for real), or something else narrowed the distribution",
                        tw.mean_abs_l));
            else if (!abnormal && tw.twinning_suspected)
                Warn(doc, PathologyCode::TWINNING, fmt::format(
                        "Twinning is indicated ({}) - refinement against the merged data needs a twin law",
                        TwinningVerdictLine(tw)));
            else if (tw.l_test_pairs >= MIN_TWIN_STATISTIC_PAIRS && tw.laue_class_was_chosen_by_promotion
                     && tw.mean_abs_l < 0.375)
                // Below a perfect twin's 0.375 the L-test says nothing about the twin fraction, but it does
                // say the intensities are at least as twin-like as a perfect twin's - and a perfect twin of
                // a subgroup, its law absorbed by the promotion, predicts exactly the data the promoted
                // group does. The promotion is then unconfirmed, however clean its operators look.
                Warn(doc, PathologyCode::TWINNING, fmt::format(
                        "The point group was promoted although the intensities read at least as twin-like as a "
                        "perfect twin's (<|L|> = {:.3f}, below 0.375): a twin of a subgroup whose law the promotion "
                        "absorbed predicts the same data, so the adopted group is not confirmed - refine in the "
                        "subgroup with that twin law too (re-run with -S to merge in it)",
                        tw.mean_abs_l));
        }

        // ---- radiation damage
        if (!result.radiation_damage_text.empty()) {
            const double db = result.merge_statistics.radiation_damage_delta_b;
            // A number, or a word saying why there is none: NOT_A_TREND where the per-batch curve was
            // measured but no straight line describes it, NOT_MEASURED where the monitor could not run.
            if (std::isfinite(db))
                Add(s, KeyReal("RADIATION_DAMAGE_RELATIVE_B", db, "{:.2f}"));
            else
                Add(s, KeyEnum("RADIATION_DAMAGE_RELATIVE_B",
                               result.merge_statistics.radiation_damage_b_batch.empty()
                                       ? "NOT_MEASURED" : "NOT_A_TREND",
                               {"NOT_MEASURED", "NOT_A_TREND"}));
            Add(s, Blank());
            if (std::isfinite(db))
                Add(s, Prose(fmt::format(
                        " Radiation damage: the relative B changes by {:+.2f} A^2 over the sweep{}.",
                        db, db < 2.0 ? ", which is negligible" : "")));
            Add(s, Prose("\n" + result.radiation_damage_text, true));
        }

        // ---- sweep quality
        {
            const auto &sq = result.merge_statistics.sweep_quality;
            // Whether the degraded ranges together are a condition of the data set, or a few frames the
            // table and the summary line account for.
            double degraded_deg = 0.0;
            for (const auto &r : sq.ranges)
                degraded_deg += r.rotation_deg;
            const bool material = degraded_deg >= SWEEP_GAPS_WARNING_FRACTION * sq.sweep_deg;
            const int n_sweep_frames = sq.frames_merged + sq.frames_downgraded + sq.frames_rejected;
            auto pct = [&](int n) { return n_sweep_frames > 0 ? 100.0 * n / n_sweep_frames : 0.0; };
            // A delta-CC1/2 or its standard error that could not be measured prints as a dash - a
            // range too thin to judge is not a range that was judged and came out at zero.
            auto cc_cell = [](float v) {
                return std::isfinite(v) ? fmt::format("{:+.4f}", v) : std::string("-");
            };
            auto se_cell = [](float v) {
                return std::isfinite(v) ? fmt::format("{:.4f}", v) : std::string("-");
            };
            Add(s, KeyInt("SWEEP_QUALITY_COUNT", static_cast<int64_t>(sq.ranges.size())));
            Add(s, KeyEnum("SWEEP_QUALITY_STATUS", sq.measured ? "COMPUTED" : "NOT_COMPUTED",
                           {"COMPUTED", "NOT_COMPUTED"}, true));
            {
                std::string codes;
                for (int r = 0; r <= static_cast<int>(SweepQualityReason::InconsistentWithMerge); ++r)
                    codes += (codes.empty() ? "" : " ")
                             + std::string(SweepQualityReasonCode(static_cast<SweepQualityReason>(r)));
                Add(s, KeyText("SWEEP_QUALITY_REASONS", codes, true));
                std::string dispositions;
                for (int d = 0; d <= static_cast<int>(FrameDisposition::Rejected); ++d)
                    dispositions += (dispositions.empty() ? "" : " ")
                                    + std::string(FrameDispositionCode(static_cast<FrameDisposition>(d)));
                Add(s, KeyText("SWEEP_DISPOSITIONS", dispositions, true));
            }
            if (sq.measured) {
                Add(s, KeyInt("FRAMES_MERGED", sq.frames_merged));
                Add(s, KeyInt("FRAMES_DOWNGRADED", sq.frames_downgraded));
                Add(s, KeyInt("FRAMES_REJECTED", sq.frames_rejected));
                Add(s, KeyReal("FRAMES_REJECTED_PCT", pct(sq.frames_rejected), "{:.2f}"));
                Add(s, KeyReal("ROTATION_REJECTED_DEG", sq.rejected_deg, "{:.1f}"));
                Add(s, KeyInt("FRAMES_BLANK_START", result.blank_start_frames));
                Add(s, KeyInt("FRAMES_BLANK_END", result.blank_end_frames));
                Add(s, KeyReal("SWEEP_ROTATION", sq.sweep_deg, "{:.1f}", true));
                Add(s, KeyReal("FLUX_PEAK_TO_TROUGH", sq.flux_peak_to_trough, "{:.2f}", true));
                Add(s, KeyReal("SCALE_MODULATION_PEAK_TO_TROUGH", sq.modulation_peak_to_trough,
                               "{:.2f}", true));
            }
            Add(s, Blank());
            if (sq.measured)
                // Frames AND degrees, because a percentage of frames can be moved by re-slicing the
                // same experiment - 5% of 0.05 deg frames is not 5% of the experiment - and a percentage
                // of the rotation cannot.
                Add(s, Prose(fmt::format(
                        " Sweep: {} frames / {:.1f} deg; {} merged ({:.1f}%), {} downgraded ({:.1f}%),\n"
                        " {} rejected ({:.1f}% of frames, {:.1f} deg).",
                        n_sweep_frames, sq.sweep_deg,
                        sq.frames_merged, pct(sq.frames_merged),
                        sq.frames_downgraded, pct(sq.frames_downgraded),
                        sq.frames_rejected, pct(sq.frames_rejected), sq.rejected_deg)));
            if (result.blank_start_frames + result.blank_end_frames > 0)
                // Information, not a warning: a shutter that opened late or closed early is an ordinary
                // artefact of the experiment and says nothing about the crystal.
                Add(s, Prose(fmt::format(
                        " Sweep ends: {} frame(s) at the start and {} at the end recorded no diffraction - the\n"
                        " shutter or the beam was not on them - and were left out before scaling (counted as rejected).",
                        result.blank_start_frames, result.blank_end_frames)));
            if (sq.ranges.empty()) {
                // The empty table used to print its header and two rules around nothing on every
                // clean run - a table that says "no problem" by being blank.
                Add(s, Prose(sq.measured
                        ? fmt::format(" Sweep: no degraded ranges over {:.1f} deg - the crystal delivered evenly.",
                                      sq.sweep_deg)
                        : std::string(" Sweep quality was not measured on this run.")));
            } else {
                Add(s, Prose(" Stretches of the sweep over which the crystal delivered much less than the rest of\n"
                             " the run. SEVERITY is the fraction of the run's typical diffracting power missing over\n"
                             " the range; SCALE and CC are relative to the run median; INDEXED is the fraction of the\n"
                             " range's frames that were scaled at all. DELTA_CC_HALF is what keeping the range costs\n"
                             " the merged intensities - the overall CC1/2 with it minus the CC1/2 without it, over the\n"
                             " reflections it touches - beside the standard error of a CC1/2 on that many reflections.\n"
                             " A range is REJECTED only where that cost puts it well below the rest of this run's own\n"
                             " batches, is several standard errors below zero, AND every one of its frames is one the\n"
                             " SCALE and CC channels call worse than a typical frame of the run; everything else is\n"
                             " DOWNGRADED, which means it stays in the merge at the reduced weight its own scale and\n"
                             " sigmas give it. Weak but consistent data belong in the merge.\n"));
                ReportEntry e;
                e.kind = ReportEntry::Kind::Table;
                e.table.columns = {"FIRST_IMAGE", "LAST_IMAGE", "N_IMAGES", "ROTATION", "REASON",
                                   "SEVERITY", "SCALE", "CC", "INDEXED", "DISPOSITION",
                                   "DELTA_CC_HALF", "DELTA_CC_HALF_SE"};
                e.table.text_header =
                        "  FIRST_IMAGE   LAST_IMAGE   N_IMAGES  ROTATION  REASON                SEVERITY   SCALE      CC   INDEXED  DISPOSITION  DELTA_CC_HALF  DELTA_CC_HALF_SE\n"
                        "  -----------  -----------  ---------  --------  --------------------  --------  ------  ------  --------  -----------  -------------  ----------------";
                for (const auto &r : sq.ranges) {
                    e.table.text_rows.push_back(fmt::format(
                            "  {:11d}  {:11d}  {:9d}  {:8.1f}  {:<20}  {:8.2f}  {:6.2f}  {:6.2f}  {:8.2f}  {:<11}  {:>13}  {:>16}",
                            r.first_image, r.last_image, r.last_image - r.first_image + 1,
                            r.rotation_deg, SweepQualityReasonCode(r.reason), r.severity,
                            r.mean_relative_scale, r.mean_relative_cc, r.indexed_fraction,
                            FrameDispositionCode(r.disposition), cc_cell(r.delta_cc_half),
                            se_cell(r.delta_cc_half_se)));
                    std::vector<ReportValue> row;
                    row.push_back(KeyInt("", r.first_image).value);
                    row.push_back(KeyInt("", r.last_image).value);
                    row.push_back(KeyInt("", r.last_image - r.first_image + 1).value);
                    row.push_back(KeyReal("", r.rotation_deg, "{:.1f}").value);
                    row.push_back(KeyText("", SweepQualityReasonCode(r.reason)).value);
                    row.push_back(KeyReal("", r.severity, "{:.2f}").value);
                    row.push_back(KeyReal("", r.mean_relative_scale, "{:.2f}").value);
                    row.push_back(KeyReal("", r.mean_relative_cc, "{:.2f}").value);
                    row.push_back(KeyReal("", r.indexed_fraction, "{:.2f}").value);
                    row.push_back(KeyText("", FrameDispositionCode(r.disposition)).value);
                    row.push_back(KeyText("", cc_cell(r.delta_cc_half)).value);
                    row.push_back(KeyText("", se_cell(r.delta_cc_half_se)).value);
                    e.table.cells.push_back(std::move(row));
                    const bool rejected = r.disposition == FrameDisposition::Rejected;
                    std::string cost;
                    if (!std::isfinite(r.delta_cc_half))
                        cost = rejected ? " - REJECTED"
                                        : " - kept at their own reduced weight; too few reflections to "
                                          "measure what they cost";
                    else if (rejected)
                        cost = fmt::format(" - REJECTED: keeping them lowered CC1/2 by {:.4f} +/- {:.4f} "
                                           "over the reflections they touch",
                                           -r.delta_cc_half, r.delta_cc_half_se);
                    else
                        cost = fmt::format(" - kept at their own reduced weight; removing them would change "
                                           "CC1/2 by {:+.4f} +/- {:.4f} over the reflections they touch",
                                           -r.delta_cc_half, r.delta_cc_half_se);
                    // A stretch the merge removed whole (RotationScaleMerge::TakenOut) is out of the data, and
                    // may still be data of its own: named as the frames to process alone. Stretches removed one
                    // after the other can overlap; the range is all of them that this one touches.
                    int s0 = r.last_image + 1, s1 = r.first_image - 1;
                    for (const auto &[f0, f1] : sq.removed_stretches)
                        if (rejected && f0 <= r.last_image && r.first_image <= f1) {
                            s0 = std::min(s0, f0);
                            s1 = std::max(s1, f1);
                        }
                    if (s0 <= s1)
                        cost += fmt::format(". The stretch removed whole may be another crystal, radiation-damaged "
                                            "or dead data; -s {} -e {} processes it on its own",
                                            result.first_image + s0 * result.image_stride,
                                            result.first_image + s1 * result.image_stride + 1);
                    Warn(doc, PathologyCode::SWEEP_GAPS, fmt::format(
                            "Frames {}-{} {} ({:.1f} deg, scale {:.2f} and CC {:.2f} of the run, {:.0f}% scaled){}",
                            r.first_image, r.last_image, SweepQualityReasonText(r.reason),
                            r.rotation_deg, r.mean_relative_scale, r.mean_relative_cc,
                            100.0 * r.indexed_fraction, cost), !material);
                }
                Add(s, std::move(e));
            }
        }

        // ---- how the crystal sat on the spindle
        if (result.spindle_lost_unique_fraction.has_value())
            Add(s, KeyReal("SPINDLE_LOST_UNIQUE_FRACTION", *result.spindle_lost_unique_fraction, "{:.4f}"));
        if (result.spindle_symmetry_axis_deg.has_value()) {
            Add(s, KeyReal("SPINDLE_SYMMETRY_AXIS_ANGLE_DEG", *result.spindle_symmetry_axis_deg,
                           "{:.1f}", true));
            Add(s, KeyInt("SPINDLE_SYMMETRY_AXIS_ORDER", result.spindle_symmetry_axis_order, true));
        }
        if (result.spindle_lost_unique_fraction.has_value()) {
            Add(s, Blank());
            Add(s, Prose(*result.spindle_lost_unique_fraction > 0.0
                    ? fmt::format(" Mounting: the sweep's blind cone about the spindle costs {:.1f}% of the unique\n"
                                  " reflections, which the measured point group cannot recover however long the\n"
                                  " run.", 100.0 * *result.spindle_lost_unique_fraction)
                    : std::string(" Mounting: the crystal's symmetry axis was far enough off the spindle that the\n"
                                  " blind cone costs no unique reflections.")));
        }

        // ---- advice on the next collection. A warning says what is wrong with this data set, an
        //      advice what to change at the next one, and by how much. Given only where the evidence is
        //      firm and the gain worth a collection, so most runs carry none (docs/RUGNUX_REPORT.md).
        if (merged && rotation && result.joint_sweeps.empty()) {
            // Geometry: what the sweep brought through the Ewald sphere to the signal limit, in this
            // crystal's orientation and point group, against a full turn (SweepCoverage.h). Exact, so
            // the only judgement is whether the gain is worth it.
            constexpr double ADVICE_MIN_GAIN = 0.05;   // of the unique reflections to the signal limit
            const auto gonio = experiment.GetGoniometer();
            const auto &lattice = result.end_message.rotation_lattice;
            const double d = completeness_fit.d_min;
            if (gonio && lattice && result.space_group && completeness_fit.measured) {
                const double a = gonio->GetAngle_deg(static_cast<float>(result.first_image));
                const double b = gonio->GetAngle_deg(static_cast<float>(
                        result.first_image + static_cast<int64_t>(result.images_processed) * result.image_stride));
                const auto f = ForecastSweepCoverage(*result.space_group, *lattice, *gonio,
                                                     experiment.GetScatteringVector(), d,
                                                     std::min(a, b), std::max(a, b));
                if (f) {
                    Add(s, KeyReal("SWEEP_COVERAGE", 100.0 * f->measured_fraction, "{:.1f}"));
                    Add(s, KeyReal("SWEEP_COVERAGE_FULL_TURN", 100.0 * f->asymptote_fraction, "{:.1f}"));
                    const auto more = f->DegreesTo(f->asymptote_fraction - 0.01);
                    if (more && f->asymptote_fraction - f->measured_fraction >= ADVICE_MIN_GAIN) {
                        Add(s, KeyReal("ADVICE_EXTEND_ROTATION_DEG", *more, "{:.0f}"));
                        advice.emplace_back("EXTEND_ROTATION", fmt::format(
                                "collect {:.0f} deg more about the same spindle: the sweep brought {:.1f}% of the "
                                "unique reflections to {:.2f} A into reflecting position ({:.1f}% measured), the "
                                "extension brings {:.1f}% of the {:.1f}% a full turn can",
                                *more, 100.0 * f->measured_fraction, d, completeness_fit.percent,
                                100.0 * (f->asymptote_fraction - 0.01), 100.0 * f->asymptote_fraction));
                    }
                }
            }
            // The blind cone about the spindle, which no length of sweep measures (SPINDLE_CAP): a
            // second sweep about a spindle tilted far enough that the two cones leave under 1% blind to
            // both (Dauter (1999) Acta Cryst. D55, 1703-1717).
            if (result.spindle_lost_unique_fraction.value_or(0.0) >= ADVICE_MIN_GAIN && d > 0) {
                const double tilt = SecondSweepTilt_deg(experiment.GetWavelength_A(), d, 0.01);
                Add(s, KeyReal("ADVICE_REORIENT_TILT_DEG", tilt, "{:.0f}"));
                advice.emplace_back("REORIENT_CRYSTAL", fmt::format(
                        "collect a second sweep with the crystal tilted by at least {:.0f} deg against the "
                        "spindle, in any direction (kappa, chi or a re-mount): the blind cone about it holds "
                        "{:.1f}% of the unique reflections, which no length of sweep about this spindle measures",
                        tilt, 100.0 * *result.spindle_lost_unique_fraction));
            }
        }

        // ---- anisotropy
        const auto &an = result.merge_statistics.anisotropy;
        if (merged && an.n_reflections > 0) {
            Add(s, KeyEnum("ANISOTROPY_VERDICT", AnisotropyVerdictCode(an.verdict),
                           {"DETECTED", "NOT_DETECTED", "CANNOT_DETERMINE"}));
            Add(s, KeyEnum("ANISOTROPY_DETECTED_BY",
                           an.tensor_detected && an.directional_detected ? "BOTH"
                           : an.tensor_detected ? "TENSOR" : an.directional_detected ? "DIRECTIONAL" : "NONE",
                           {"TENSOR", "DIRECTIONAL", "BOTH", "NONE"}));
            Add(s, KeyReal("ANISOTROPY_DELTA_B", an.delta_b, "{:.2f}"));
            // The one rule again: a direction the fit could not limit prints "-", and a triplet
            // with no measured direction at all writes no key - never the word "nan".
            if (std::isfinite(an.d_min_axis[0]) || std::isfinite(an.d_min_axis[1])
                || std::isfinite(an.d_min_axis[2])) {
                std::string principal;
                for (int i = 0; i < 3; ++i)
                    principal += (i ? " " : "") + (std::isfinite(an.d_min_axis[i])
                            ? fmt::format("{:.2f}", an.d_min_axis[i]) : std::string("-"));
                Add(s, KeyText("ANISOTROPY_D_MIN_PRINCIPAL", principal));
            }
            if (std::isfinite(an.d_min_spread)) {
                Add(s, KeyReal("ANISOTROPY_D_MIN_SPREAD", an.d_min_spread, "{:.2f}"));
                Add(s, KeyReal("ANISOTROPY_D_MIN_RATIO", an.d_min_ratio, "{:.3f}"));
            }

            // The gate's internals. Correct, and none of it changes what a user does next; the verdict
            // key above already carries the decision they were computed to make.
            Add(s, KeyInt("ANISOTROPY_FREE_DIRECTIONS", an.n_free_parameters, true));
            Add(s, KeyReal("ANISOTROPY_DELTA_B_LINEAR", an.delta_b_linear, "{:.2f}", true));
            Add(s, KeyText("ANISOTROPY_PRINCIPAL_B",
                           fmt::format("{:.2f} {:.2f} {:.2f}", an.eigenvalue[0] - an.eigenvalue[2],
                                       an.eigenvalue[1] - an.eigenvalue[2], 0.0), true));
            // Capped, because the uncapped value is the Debye-Waller factor of the fitted deltaB
            // evaluated at the GLOBAL d_min - far beyond where the weak direction has any data at all
            // - and printing six figures of it states something unphysical.
            Add(s, KeyText("ANISOTROPY_FOLD_WEAKENING",
                           an.fold_weakening > 1000.0 ? std::string("> 1000")
                                                      : fmt::format("{:.1f}", an.fold_weakening), true));
            Add(s, KeyText("ANISOTROPY_D_MIN_CENSORED",
                           fmt::format("{} {} {}", an.d_min_censored[0] ? 1 : 0,
                                       an.d_min_censored[1] ? 1 : 0, an.d_min_censored[2] ? 1 : 0), true));
            // Skipping the non-finite entries: a cone too sparse to cross the threshold leaves its
            // limit NaN, and every comparison against NaN is false, so a bare min_element returns
            // element 0 and prints nan even where the other two are measured.
            const double *best_axis = nullptr;
            for (const double *p = an.d_min_axis; p != an.d_min_axis + 3; ++p)
                if (std::isfinite(*p) && (!best_axis || *p < *best_axis))
                    best_axis = p;
            if (best_axis)
                Add(s, KeyReal("ANISOTROPY_D_MIN_BEST", *best_axis, "{:.2f}", true));
            Add(s, KeyText("ANISOTROPY_SHAPE", AnisotropyShapeCode(an.shape), true));
            Add(s, KeyReal("ANISOTROPY_SHAPE_INTERCEPT", an.shape_intercept, "{:.3f}", true));
            Add(s, KeyReal("ANISOTROPY_SHAPE_INTERCEPT_Z", an.shape_intercept_z, "{:.1f}", true));
            Add(s, KeyReal("ANISOTROPY_SHAPE_SLOPE", an.shape_slope, "{:.2f}", true));
            Add(s, KeyReal("ANISOTROPY_SHAPE_RESIDUAL", an.shape_residual, "{:.1f}", true));
            Add(s, KeyInt("ANISOTROPY_N_OBSERVATIONS", an.n_observations, true));
            Add(s, KeyReal("ANISOTROPY_SIGMA_SYSTEMATIC", an.sigma_systematic, "{:.3f}", true));
            Add(s, KeyReal("ANISOTROPY_FORBIDDEN_Z", an.forbidden_z, "{:.1f}", true));
            Add(s, KeyReal("ANISOTROPY_FLOOR", an.floor, "{:.3f}", true));
            Add(s, KeyReal("ANISOTROPY_SIGNIFICANCE", an.significance, "{:.2f}", true));
            Add(s, KeyReal("ANISOTROPY_DETECTION_LIMIT", an.detection_limit, "{:.2f}", true));
            Add(s, KeyReal("ANISOTROPY_WEAK_CONE_I_SIGMA", an.weak_cone_i_over_sigma, "{:.2f}", true));
            Add(s, KeyReal("ANISOTROPY_WEAK_CONE_I_SIGMA_SE", an.weak_cone_i_over_sigma_se, "{:.2f}", true));
            Add(s, KeyReal("ANISOTROPY_BEST_CONE_I_SIGMA", an.best_cone_i_over_sigma, "{:.2f}", true));
            Add(s, KeyReal("ANISOTROPY_BEST_CONE_I_SIGMA_SE", an.best_cone_i_over_sigma_se, "{:.2f}", true));

            const double *worst = nullptr, *best = nullptr;
            for (const double *p = an.d_min_axis; p != an.d_min_axis + 3; ++p) {
                if (!std::isfinite(*p))
                    continue;
                if (!worst || *p > *worst) worst = p;
                if (!best || *p < *best) best = p;
            }
            const auto along = [&](const double *it) {
                const int n = static_cast<int>(it - an.d_min_axis);
                return result.consensus_cell
                       ? ReciprocalAxisLabel(*result.consensus_cell, an.eigenvector[n])
                       : fmt::format("principal direction {}", n + 1);
            };
            // Severity in the one unit a user feels - how far apart the diffraction limits are, as a
            // ratio, so that it means the same at 4 A as at 1 A - and never in the confidence of the
            // detection. "DETECTED (strong)" meant statistically established and was read as severely
            // anisotropic on every second dataset in the corpus.
            const char *severity = an.d_min_ratio < ANISOTROPY_LIMIT_RATIO_NOTICEABLE ? "measurable but small"
                                 : an.d_min_ratio < ANISOTROPY_LIMIT_RATIO_STRONG     ? "noticeable"
                                                                                      : "STRONG";
            Add(s, Blank());
            if (an.verdict == AnisotropyVerdict::Detected && worst && best && worst != best) {
                std::string p = fmt::format(
                        " Anisotropy: {}. Diffraction reaches {:.2f} A along {} and {:.2f} A along {}\n"
                        " (a factor {:.2f} in resolution; deltaB {:.1f} A^2).", severity, *best, along(best),
                        *worst, along(worst), an.d_min_ratio, an.delta_b);
                // "Censored" is survival-analysis jargon for good news, and it read as an accusation.
                // The whole content of the flag, in plain words:
                const int worst_i = static_cast<int>(worst - an.d_min_axis);
                if (an.d_min_censored[worst_i])
                    p += fmt::format("\n Along {} the crystal reaches AT LEAST {:.2f} A - the measured data"
                                     " end before\n the signal does.", along(worst), *worst);
                p += "\n No intensity was corrected and no reflection removed for it; only the French-Wilson\n"
                     " amplitudes (F) take the direction into account, through their Wilson prior.";
                Add(s, Prose(p));
            } else if (an.verdict == AnisotropyVerdict::Detected) {
                Add(s, Prose(fmt::format(
                        " Anisotropy: {} (deltaB {:.1f} A^2). No intensity was corrected and no reflection\n"
                        " removed for it; only the French-Wilson amplitudes (F) take the direction into account.",
                        severity, an.delta_b)));
            } else if (an.verdict == AnisotropyVerdict::CannotDetermine) {
                std::string p = " Anisotropy: the tensor cannot be tested - " + an.refusal + ".";
                if (worst && best && worst != best)
                    p += fmt::format("\n Diffraction reaches {:.2f} A along {} and {:.2f} A along {}.",
                                     *best, along(best), *worst, along(worst));
                Add(s, Prose(p));
            } else {
                Add(s, Prose(" Anisotropy: below this data set's own noise floor. No directional statement can\n"
                             " be made, and no intensity was corrected for direction."));
            }
            Add(s, Prose("\n How much the fall-off depends on direction, and whether that is established above this\n"
                         " data set's own systematic error. ANISOTROPY_DELTA_B is the range of the principal\n"
                         " components of the anisotropy tensor, on the ordinary crystallographic B scale (the same\n"
                         " scale as phenix.xtriage's B_cart and ctruncate's anisotropic B), fitted on intensities\n"
                         " with nothing dropped. Expect those amplitude-based tools to return less: they drop the\n"
                         " non-positive intensities and fit one Wilson curve over the whole range, which flattens\n"
                         " the fall-off wherever a direction is weak - by a quarter on a typical crystal, several-\n"
                         " fold on one whose weakest direction stops diffracting inside the measured range.\n"
                         " ANISOTROPY_SIGNIFICANCE gates ANISOTROPY_DELTA_B_LINEAR, the part of the deltaB that\n"
                         " follows exp(-1/2 s^T B s), which is not the same number. The grade (small, noticeable,\n"
                         " STRONG) is read on ANISOTROPY_D_MIN_RATIO, the weakest directional limit over the best,\n"
                         " so that it means the same at every resolution. A 1 in ANISOTROPY_D_MIN_CENSORED marks a\n"
                         " direction whose limit is the edge of the measured data rather than the crystal's own.\n"
                         " ANISOTROPY_FOLD_WEAKENING is evaluated at the GLOBAL d_min, which extrapolates past the\n"
                         " weak direction's own limit, and is capped at 1000 here for that reason.", true));
            if (fitted_resolution && best_axis)
                Add(s, Prose(fmt::format(
                        " Three resolutions, three questions. INCLUDE_RESOLUTION_RANGE ({:.2f} A) is what was\n"
                        " WRITTEN, deliberately one shell past the fit. FITTED_RESOLUTION ({:.2f} A) is where the\n"
                        " isotropic CC1/2 fall-off crosses its target. ANISOTROPY_D_MIN_BEST ({:.2f} A) is how far\n"
                        " the crystal reaches along its strongest direction. None of the three is wrong; quoting\n"
                        " one without saying which it is, is.",
                        result.merge_statistics.overall.d_min, *fitted_resolution, *best_axis), true));

            if (an.verdict == AnisotropyVerdict::Detected && an.d_min_ratio >= ANISOTROPY_LIMIT_RATIO_STRONG) {
                if (worst && best && worst != best)
                    Warn(doc, PathologyCode::ANISOTROPY, fmt::format(
                            "Diffraction is anisotropic (deltaB {:.1f} A^2; the diffraction limit is {:.2f} A "
                            "along {} and {:.2f} A along {}) - refinement and map interpretation should allow "
                            "for it; no intensity has been corrected for it here",
                            an.delta_b, *worst, along(worst), *best, along(best)));
                else
                    Warn(doc, PathologyCode::ANISOTROPY, fmt::format(
                            "Diffraction is anisotropic (deltaB {:.1f} A^2) - refinement and map "
                            "interpretation should allow for it; no intensity has been corrected for it here",
                            an.delta_b));
            }
        }
        doc.sections.push_back(std::move(s));
    }

    // -------------------------------------------------- 5. MODEL VALIDATION
    if (result.model_validation.has_value() || result.model_prior.has_value()) {
        // A prediction molecular replacement did not place has no validation at all: read as one not performed.
        ModelValidationResult unplaced;
        if (!result.model_validation) {
            const auto &mp = *result.model_prior;
            unplaced.model_name = mp.model_name;
            unplaced.failure_reason = mp.ok ? "molecular replacement did not place the model"
                                            : "the model could not be searched for: " + mp.failure_reason;
        }
        const auto &mv = result.model_validation ? *result.model_validation : unplaced;
        const bool by_mr = result.model_placement == "MR";
        const bool mr_hand = by_mr && result.model_prior->hand_check.adopted;
        ReportSection s;
        s.title = "5. MODEL VALIDATION";
        Add(s, KeyText("MODEL_FILE", mv.model_name));
        if (!result.model_placement.empty())
            Add(s, KeyEnum("MODEL_PLACEMENT", result.model_placement, {"RIGID_BODY", "MR", "NOT_PLACED"}));
        if (!mv.ok) {
            Add(s, KeyEnum("MODEL_VALIDATION", mv.cell_mismatch ? "CELL_MISMATCH" : "NOT_PERFORMED",
                           {"PERFORMED", "NOT_PERFORMED", "CELL_MISMATCH"}));
            Add(s, KeyText("MODEL_VALIDATION_REASON", mv.failure_reason));
            Add(s, Blank());
            Add(s, Prose(" A model was given but could not be used or placed, so there are no R-factors and no\n"
                         " maps. Everything else in this report is unaffected: the merge does not depend on the model."));
        } else {
            Add(s, KeyEnum("MODEL_VALIDATION", "PERFORMED", {"PERFORMED", "NOT_PERFORMED", "CELL_MISMATCH"}));
            Add(s, KeyInt("MODEL_SPACE_GROUP_NUMBER", mv.model_space_group_number));
            Add(s, KeyReal("R_WORK", mv.r_work, "{:.4f}"));
            Add(s, KeyReal("R_FREE", mv.r_free, "{:.4f}"));
            Add(s, KeyInt("R_WORK_REFLECTIONS", mv.n_work));
            Add(s, KeyInt("R_FREE_REFLECTIONS", mv.n_free));
            Add(s, KeyEnum("R_FREE_FLAGS", result.free_flags_source, {"DRAWN", "REFERENCE", "FILE"}));
            // The pair to read BETWEEN two runs, where R_WORK / R_FREE cannot be - see the prose at
            // the end of this section and the note in ModelValidation.h.
            if (std::isfinite(mv.r_model_shell_scaled)) {
                Add(s, KeyReal("R_MODEL", mv.r_model, "{:.4f}"));
                Add(s, KeyReal("R_MODEL_SHELL_SCALED", mv.r_model_shell_scaled, "{:.4f}"));
                Add(s, KeyInt("R_MODEL_REFLECTIONS", mv.n_model));
                Add(s, KeyReal("MODEL_RADIAL_MISFIT", mv.radial_misfit, "{:.3f}"));
                Add(s, KeyInt("MODEL_RADIAL_SHELLS", mv.shell_scale_bins, true));
            }
            Add(s, KeyReal("BULK_SOLVENT_K_SOL", mv.k_sol, "{:.3f}", true));
            Add(s, KeyReal("BULK_SOLVENT_B_SOL", mv.b_sol, "{:.1f}", true));
            Add(s, KeyReal("SCALE_OVERALL", mv.k_overall, "{:.4f}", true));
            // The rigid body's verdict, against its null; absent where no rigid body was tried (a prediction,
            // --mr) or the null could not be built. A molecular-replacement placement never makes it.
            if (mv.fit_tested) {
                Add(s, KeyEnum("MODEL_FIT", mv.model_fits ? "ACCEPTED" : "REJECTED", {"ACCEPTED", "REJECTED"}));
                Add(s, KeyText("MODEL_FIT_STATISTIC", "R_WORK", true));
                Add(s, KeyReal("MODEL_FIT_VALUE", mv.r_work, "{:.4f}", true));
                Add(s, KeyReal("MODEL_FIT_NULL_MEAN", mv.null_r_work_mean, "{:.4f}", true));
                Add(s, KeyReal("MODEL_FIT_NULL_SD", mv.null_r_work_sd, "{:.4f}", true));
                Add(s, KeyInt("MODEL_FIT_NULL_REPLICATES", mv.null_replicates, true));
                Add(s, KeyReal("MODEL_FIT_SIGMA", mv.r_work_sigma, "{:+.2f}"));
            } else if (!mv.fit_not_tested_reason.empty())
                Add(s, KeyText("MODEL_FIT_NOT_TESTED", mv.fit_not_tested_reason));
            Add(s, KeyEnum("RIGID_BODY", mv.rigid_body_applied ? "APPLIED" : "NOT_APPLIED",
                           {"APPLIED", "NOT_APPLIED"}));
            if (mv.rigid_body_applied) {
                Add(s, KeyReal("RIGID_BODY_ROTATION_DEG", mv.rigid_body_angle_deg, "{:.3f}"));
                Add(s, KeyReal("RIGID_BODY_SHIFT_A", mv.rigid_body_shift_A, "{:.3f}"));
                Add(s, KeyReal("R_FREE_BEFORE_RIGID_BODY", mv.r_free_before_rigid_body, "{:.4f}"));
            }
            Add(s, KeyText("MAP_COEFFICIENTS", "2mFo-DFc / mFo-DFc"));
            Add(s, KeyInt("MAP_SIGMA_A_SHELLS", mv.sigma_a_shells, true));
            Add(s, KeyReal("MAP_MEAN_FOM", mv.mean_fom, "{:.3f}"));
            Add(s, KeyReal("MEAN_ATOM_DENSITY_SIGMA", mv.mean_atom_density_sigma, "{:.2f}"));
            if (!mv.cc_model_shells.empty()) {
                Add(s, KeyReal("CC_MODEL_OVERALL", mv.cc_model_overall, "{:.4f}"));
                Add(s, KeyInt("CC_MODEL_REFLECTIONS", mv.cc_model_n));
                // The finest shell in which the model confirms signal: it and the shell coarser than it
                // both 3 sigma above their null. One shell alone clears that by chance among a dozen
                // (measured on wrong models: once in 216 shells), while signal runs on over neighbouring
                // shells. A LOWER BOUND on the useful resolution and nothing else: shells past it are not
                // thereby empty, only unconfirmed by this model.
                constexpr double CC_MODEL_SIGNIFICANT = 3.0;
                float confirmed = 0.0f;
                for (size_t i = 1; i < mv.cc_model_shells.size(); i++)
                    if (mv.cc_model_shells[i].sigma >= CC_MODEL_SIGNIFICANT
                        && mv.cc_model_shells[i - 1].sigma >= CC_MODEL_SIGNIFICANT)
                        confirmed = mv.cc_model_shells[i].d_min;
                if (confirmed > 0.0f)
                    Add(s, KeyReal("CC_MODEL_CONFIRMED_TO_D_MIN", confirmed, "{:.2f}"));
                else
                    Add(s, KeyEnum("CC_MODEL_CONFIRMED_TO_D_MIN", "NONE", {"NONE"}));
            }
            if (!mv.anomalous_sites.empty()) {
                Add(s, KeyInt("ANOMALOUS_BIJVOET_PAIRS", mv.anomalous_pairs));
                if (mv.anomalous_scatterers > 0) {
                    Add(s, KeyInt("ANOMALOUS_SCATTERERS", mv.anomalous_scatterers));
                    Add(s, KeyReal("ANOMALOUS_SCATTERER_MEAN_SIGMA", mv.anomalous_scatterer_mean_sigma, "{:.2f}"));
                }
                for (size_t i = 0; i < mv.anomalous_sites.size(); i++)
                    // Two digits so the ten keys are the same width and the values line up.
                    Add(s, KeyText(fmt::format("ANOMALOUS_SITE_{:02}", i + 1).c_str(),
                                   fmt::format("{:<18} {:6.2f} sigma", mv.anomalous_sites[i].label,
                                               mv.anomalous_sites[i].sigma)));
                Add(s, KeyInt("ANOMALOUS_UNEXPLAINED_PEAKS", static_cast<int64_t>(mv.anomalous_unexplained.size())));
                for (size_t i = 0; i < mv.anomalous_unexplained.size(); i++) {
                    const auto &p = mv.anomalous_unexplained[i];
                    Add(s, KeyText(fmt::format("ANOMALOUS_UNEXPLAINED_PEAK_{:02}", i + 1).c_str(),
                                   fmt::format("{:6.2f} sigma at {:.2f} {:.2f} {:.2f}, {:.2f} A from {}", p.sigma,
                                               p.pos.x, p.pos.y, p.pos.z, p.nearest_atom_distance, p.nearest_atom)));
                }
            }
            const bool took_indexing = !(mv.indexing_op == gemmi::Op::identity());
            // What the model wrote into the answer's files, and by which route: the rigid body may take the
            // enantiomorph and the indexing, molecular replacement only the enantiomorph.
            Add(s, KeyEnum("MODEL_DECISIONS_TAKEN",
                           mr_hand ? "MR_ENANTIOMORPH"
                           : mv.adopted_model_enantiomorph
                               ? (took_indexing ? "ENANTIOMORPH+INDEXING" : "ENANTIOMORPH")
                               : (took_indexing ? "INDEXING" : "NONE"),
                           {"NONE", "INDEXING", "ENANTIOMORPH", "ENANTIOMORPH+INDEXING", "MR_ENANTIOMORPH"}));
            Add(s, KeyBool("MODEL_ENANTIOMORPH_ADOPTED", mv.adopted_model_enantiomorph || mr_hand));
            Add(s, KeyText("MODEL_INDEXING_OPERATOR", mv.indexing_op.triplet()));
            if (!(mv.change_of_basis_op == gemmi::Op::identity()))
                Add(s, KeyText("MODEL_CHANGE_OF_BASIS", mv.change_of_basis_op.triplet()));
            if (!mv.setting_as_read.empty())
                Add(s, KeyText("MODEL_SETTING_AS_READ", mv.setting_as_read));
            if (mv.indexing_probed) {
                Add(s, KeyReal("MODEL_INDEXING_MARGIN", mv.indexing_margin, "{:.4f}", true));
                Add(s, KeyText("MODEL_INDEXING_MARGIN_NULL",
                               fmt::format("{:.4f} +- {:.4f}", mv.indexing_margin_null_mean,
                                           mv.indexing_margin_null_sd), true));
                Add(s, KeyReal("MODEL_INDEXING_MARGIN_SIGMA", mv.indexing_margin_sigma, "{:+.2f}", true));
            }
            if (mv.ok && !output_prefix.empty())
                Add(s, KeyText("MAPS_PREFIX", output_prefix + mv.maps_suffix));
            // The model's choice of another group or of the twin hypothesis' subgroup, by either route: files of
            // their own, never the answer's.
            if (!result.model_prior_file_suffix.empty()) {
                Add(s, KeyText("MODEL_CHOICE_FILE_PREFIX", output_prefix + result.model_prior_file_suffix));
                Add(s, KeyText("MODEL_CHOICE_SPACE_GROUP", result.model_prior_file_space_group));
                Add(s, KeyText("MODEL_CHOICE_TWIN_LAW", result.model_prior_file_twin_law.empty()
                                                         ? std::string("NONE") : result.model_prior_file_twin_law));
            }
            if (!result.model_choice_decided_by.empty())
                Add(s, KeyEnum("MODEL_CHOICE_DECIDED_BY", result.model_choice_decided_by, {"VALIDATION", "REFINEMENT"}));
            // Two symmetry hypotheses the model fitted alike, both refined: the rival's numbers, beside the
            // REFINE_ keys of the one kept.
            if (result.rival_refinement) {
                const auto &rr = *result.rival_refinement;
                Add(s, KeyText("RIVAL_REFINE_SPACE_GROUP", rr.space_group));
                Add(s, KeyEnum("RIVAL_REFINE_MERGE", rr.merge, {"MERGE", "TWIN_SUBGROUP_MERGE"}));
                Add(s, KeyReal("RIVAL_REFINE_R_WORK", rr.r_work, "{:.4f}"));
                Add(s, KeyReal("RIVAL_REFINE_R_FREE", rr.r_free, "{:.4f}"));
                Add(s, KeyText("RIVAL_REFINE_TWIN", rr.twin.empty() ? std::string("NONE") : rr.twin));
                if (!rr.twin_law.empty())
                    Add(s, KeyText("RIVAL_REFINE_TWIN_LAW", rr.twin_law));
                Add(s, KeyBool("RIVAL_REFINE_REPLACED", rr.replaced));
                Add(s, Prose(fmt::format(
                        " The model fitted the answer's merge and the twin hypothesis' within {:.2f} in R-free\n"
                        " before refinement, so both were refined. {} refined to R-free {:.4f}, the rival {} to\n"
                        " {:.4f}; the rival {} the model's choice (it has to refine better by {:.2f}).",
                        0.03, rr.chosen_space_group, rr.chosen_r_free, rr.space_group, rr.r_free,
                        rr.replaced ? "became" : "did not replace", 0.01)));
            }
            // The twin hypothesis (section 4): the model scored against that merge too, and which of
            // the two the maps and the placed model were made from. The keys above are the answer's.
            const auto &twin_tested = result.model_twin_subgroup_merge ? result.model_twin_subgroup_merge
                                                                       : result.twin_subgroup_merge;
            if (twin_tested && twin_tested->model_validation) {
                const auto &t = *twin_tested;
                const auto &tv = *t.model_validation;
                Add(s, KeyEnum("MAPS_FROM", t.maps_from_this_merge ? "TWIN_SUBGROUP_MERGE" : "MERGE",
                               {"MERGE", "TWIN_SUBGROUP_MERGE"}));
                if (tv.ok) {
                    Add(s, KeyReal("TWIN_SUBGROUP_R_WORK", tv.r_work, "{:.4f}"));
                    Add(s, KeyReal("TWIN_SUBGROUP_R_FREE", tv.r_free, "{:.4f}"));
                    if (tv.twin_target) {
                        Add(s, KeyReal("TWIN_SUBGROUP_R_WORK_TWINNED", tv.r_work_twin, "{:.4f}"));
                        Add(s, KeyReal("TWIN_SUBGROUP_R_FREE_TWINNED", tv.r_free_twin, "{:.4f}"));
                        Add(s, KeyReal("TWIN_SUBGROUP_MODEL_TWIN_FRACTION", tv.twin_fraction, "{:.2f}"));
                    }
                }
                Add(s, Blank());
                Add(s, Prose(fmt::format(
                        " The model was also scored against the twin hypothesis' merge in {} ({}.mtz): as merged,\n"
                        " and as twinned by {} - |F_twin|^2 = (1-a)|F_model(h)|^2 + a|F_model(Th)|^2, the\n"
                        " fraction a scanned on the working set. The maps and the placed model come from {},\n"
                        " the merge the model fits better on R-free ({:.4f} against {:.4f}). This chooses the\n"
                        " maps only: the answer's reflection files and every number above are the answer's.",
                        t.space_group, output_prefix + t.file_suffix, t.twin_law,
                        t.maps_from_this_merge ? "the merge in " + t.space_group : "the answer's merge",
                        tv.twin_target ? std::min(tv.r_free, tv.r_free_twin) : tv.r_free, mv.r_free)));
            }

            if (!mv.cc_model_shells.empty()) {
                Add(s, Blank());
                Add(s, Prose(" CC(model, data): the correlation of the merged intensities with the placed, scaled\n"
                             " model's |F_model|^2, on the same shells the merge table above reports, so a row here\n"
                             " can be read straight across from that shell's CC1/2, both on I/epsilon. CC_NULL is what\n"
                             " the same data reach against the model at the 26 neighbouring lattice points - what\n"
                             " any model scaled to these data shares with them, through the falloff, the anisotropic\n"
                             " B and the solvent - and SIGMA is how far CC_MODEL sits above it, in units of its\n"
                             " spread over the 26 (Fisher's transform, never narrower than on N independent\n"
                             " reflections). I/I_MODEL is the shell's\n"
                             " mean merged intensity over the model's, AFTER the model has been given its own\n"
                             " overall scale, anisotropic B and bulk solvent - so it reads 1.000 where the two\n"
                             " agree on how the data fall off with resolution, and drifts away from 1.000 where\n"
                             " they do not. It is the only number here that can see a scale shared by a whole\n"
                             " set of symmetry equivalents; R_meas, CC1/2 and chi^2 all cancel one. R_FREE is the\n"
                             " shell's part of R_FREE above: the same scaled model over the free reflections in it.\n"));
                ReportEntry e;
                e.kind = ReportEntry::Kind::Table;
                e.table.columns = {"D_MIN", "CC_MODEL", "N", "CC_NULL", "SIGMA", "I_OVER_MODEL", "R_FREE"};
                e.table.text_header = "     D_MIN  CC_MODEL          N   CC_NULL     SIGMA  I/I_MODEL    R_FREE\n"
                                      "  --------  --------  ---------  --------  --------  ---------  --------";
                for (const auto &sh : mv.cc_model_shells) {
                    if (sh.n == 0)
                        continue;
                    e.table.text_rows.push_back(fmt::format(
                            "  {:8.2f}  {:8.4f}  {:9d}  {:>8s}  {:>8s}  {:>9s}  {:>8s}", sh.d_min, sh.cc, sh.n,
                            std::isfinite(sh.cc_null) ? fmt::format("{:.4f}", sh.cc_null) : std::string("-"),
                            std::isfinite(sh.sigma) ? fmt::format("{:+.1f}", sh.sigma) : std::string("-"),
                            std::isfinite(sh.i_over_model) ? fmt::format("{:.3f}", sh.i_over_model)
                                                           : std::string("-"),
                            std::isfinite(sh.r_free) ? fmt::format("{:.4f}", sh.r_free) : std::string("-")));
                    std::vector<ReportValue> row;
                    row.push_back(KeyReal("", sh.d_min, "{:.2f}").value);
                    row.push_back(KeyReal("", sh.cc, "{:.4f}").value);
                    row.push_back(KeyInt("", sh.n).value);
                    row.push_back(KeyReal("", sh.cc_null, "{:.4f}").value);
                    row.push_back(KeyReal("", sh.sigma, "{:+.1f}").value);
                    row.push_back(KeyReal("", sh.i_over_model, "{:.3f}").value);
                    row.push_back(KeyReal("", sh.r_free, "{:.4f}").value);
                    e.table.cells.push_back(std::move(row));
                }
                Add(s, std::move(e));
                Add(s, Prose("\n"
                             " The table reads in ONE direction only. A correlation well above zero is no evidence\n"
                             " on its own: a model of an unrelated protein, scaled to these data, correlates with\n"
                             " them too, through everything the two share smoothly across a shell - which is what\n"
                             " CC_NULL measures. A shell whose correlation sits significantly above its null, beside\n"
                             " a coarser shell that does as well, carries signal the model accounts for reflection by\n"
                             " reflection, so CC_MODEL_CONFIRMED_TO_D_MIN is a lower bound on the useful resolution\n"
                             " and an argument for keeping MORE data. A shell whose correlation is near\n"
                             " zero says nothing about the data: the model may be incomplete, in the wrong hand or\n"
                             " simply wrong for this crystal, and cutting data on it would be cutting because the\n"
                             " model is poor. Nothing in the pipeline acts on these numbers."));
            }

            Add(s, Blank());
            Add(s, Prose(" R-free here measures the merged intensities against an external structure, which is what\n"
                         " CC1/2 and R_meas cannot do - they only measure the data against themselves. The model is\n"
                         " not refined, only scaled and placed, so these R-factors are higher than a refined\n"
                         " structure's and are a data-quality reading, not a refinement result. The scale and the\n"
                         " placement are both fitted on the working reflections alone, so the free set is held out\n"
                         " of the fit and not only out of the sum."));
            if (std::isfinite(mv.r_model_shell_scaled))
                Add(s, Prose(fmt::format(
                        " R_WORK and R_FREE above describe THIS dataset against this model, and that is what they\n"
                        " are for. They are not comparable with another dataset's, or with the same dataset\n"
                        " reduced differently: the model is scaled to the data by an overall factor and an\n"
                        " anisotropic B, a shape that can only bend one way with resolution, and whatever the\n"
                        " amplitudes' own radial profile does that this shape cannot follow is reported as R.\n"
                        " Two reductions with different radial profiles therefore differ in R for a reason that\n"
                        " has nothing to do with how well either fits the model.\n"
                        " R_MODEL_SHELL_SCALED ({:.4f}) is the same R with that removed - one free scale per\n"
                        " resolution shell of the table above, so only the agreement INSIDE each shell is left -\n"
                        " and it is the number to compare between runs. R_MODEL ({:.4f}) is the same sum without\n"
                        " the per-shell scale, so the gap between the two is what the radial profile cost.\n"
                        " Both are over every reflection, not the free set: nothing here is refined, so work and\n"
                        " free measure the same thing and using all of them is simply more precise.\n"
                        " MODEL_RADIAL_MISFIT ({:.3f}) is the size of that per-shell rescale, as the RMS of its\n"
                        " logarithm over {} shells: near zero means the scale already described the profile and\n"
                        " the two R values agree. Nothing is written from any of this - the maps, the map\n"
                        " coefficients and the R-factors above are untouched by it.",
                        mv.r_model_shell_scaled, mv.r_model, mv.radial_misfit, mv.shell_scale_bins)));
            if (mv.fit_tested)
                Add(s, Prose(fmt::format(
                        " MODEL_FIT says whether these data accept the model: the same model was refitted from\n"
                        " {} random orientations, and MODEL_FIT_SIGMA ({:+.2f}) is how far the real fit sits\n"
                        " above that null.", mv.null_replicates, mv.r_work_sigma)));
            if (by_mr)
                Add(s, Prose(" The model was placed by molecular replacement (MODEL_PLACEMENT, and the MR_ keys below):\n"
                             " the R-factors, the maps and CC(model, data) above are of that placement, validated\n"
                             " against the merge it was chosen on with nothing left to decide. MODEL_FIT, where\n"
                             " present, is the rigid body's verdict on the model as it was read, never the search's."));
            if (mv.fit_tested && !mv.model_fits && !by_mr)
                Add(s, Prose(fmt::format(
                        " The model was tried and REJECTED - R-work {:.4f} against {:.4f} +- {:.4f} for the same\n"
                        " model in random orientations, which is no better than chance. Nothing downstream moved:\n"
                        " the reflection files are byte for byte what a run with no model would have written.",
                        mv.r_work, mv.null_r_work_mean, mv.null_r_work_sd)));
            if (!mv.fit_not_tested_reason.empty() && !by_mr)
                Add(s, Prose(" Whether the model as given fits these data was not tested (MODEL_FIT_NOT_TESTED): it cannot be\n"
                             " put on the data's axes with its own symmetry. The R-factors above are of the model carried\n"
                             " over as it is and are no result for or against it."));
            else if (result.model_placement == "NOT_PLACED")
                Add(s, Prose(" The model is placed nowhere (MODEL_PLACEMENT): the R-factors above are of the rejected\n"
                             " placement, kept as the negative result, and no model, maps or refinement are written\n"
                             " for it."));
            if (!mv.anomalous_sites.empty())
                Add(s, Prose(" The anomalous sites are the highest peaks of the sigma-weighted anomalous difference\n"
                             " map, read at the model's own atom centres. A dataset with no anomalous signal still\n"
                             " lists ten sites; it is their height, a few sigma at most, that says so. The unexplained\n"
                             " peaks are the map's own peaks of 5 sigma or more with no atom of the model from phosphorus\n"
                             " up within 1.5 A: an ion or a heavy atom the model leaves out, or names as a lighter\n"
                             " element (a water at a metal's site), with the model's nearest atom."));
            if (took_indexing)
                Add(s, Prose(" The written reflections were reindexed into the model's frame - the operator above\n"
                             " says how - so the reflection files, the R-factors and the maps all describe one\n"
                             " indexing."));
            if (mv.adopted_model_enantiomorph)
                Add(s, Prose(" The written reflections carry the model's space group - its enantiomorph, or a group\n"
                             " of the same absences - as their own. That is a change of label and nothing else: the\n"
                             " two groups have the same rotation operations, so no reflection moved."));
            else if (mv.model_enantiomorph_candidate)
                Add(s, Prose(" The model asserts the other enantiomorph of the written space group, and that\n"
                             " assertion was NOT taken up: merged intensities cannot check it, and the anomalous\n"
                             " difference map is the only measurement here sensitive to the hand."));
            if (!mv.anomalous_sites.empty() && experiment.IsElectronSource())
                Add(s, Prose(" These are electron data: electrons scatter with no anomalous term, so the peaks of\n"
                             " this map are dynamical scattering and say nothing of the elements or of the hand."));
            if (mv.anomalous_hands_disagree && result.ModelPlaced() && !experiment.IsElectronSource())
                Warn(doc, PathologyCode::MODEL_HAND, fmt::format(
                        "The anomalous density at the model's atoms is inverted ({} reads {:.1f} sigma, deeper "
                        "than the highest peak) - the data and the model are in opposite hands. Either the model "
                        "is the wrong enantiomorph for this crystal or the data were indexed in the wrong hand; "
                        "the reflections have not been reindexed, which would have hidden which of the two it is",
                        mv.anomalous_deepest_site, mv.anomalous_deepest_sigma));
        }
        // Molecular replacement, where it ran: for a prediction, with --mr, or for a model the rigid body did
        // not place. In this section, beside the validation, since it is the same model's.
        if (result.model_prior.has_value()) {
            const auto &mp = *result.model_prior;
            Add(s, Blank());
            if (!mp.ok) {
                Add(s, KeyEnum("MR", "NOT_PERFORMED", {"PERFORMED", "NOT_PERFORMED"}));
                Add(s, KeyText("MR_REASON", mp.failure_reason));
            } else {
                Add(s, KeyEnum("MR", "PERFORMED", {"PERFORMED", "NOT_PERFORMED"}));
                Add(s, KeyEnum("MR_MODEL_KIND", mp.predicted_model ? "PREDICTED" : "EXPERIMENTAL",
                               {"PREDICTED", "EXPERIMENTAL"}));
                Add(s, KeyInt("MR_RESIDUES_READ", mp.residues_read));
                Add(s, KeyInt("MR_RESIDUES_KEPT", mp.residues_kept));
                Add(s, KeyInt("MR_PAE_DOMAINS", mp.pae_domains));
                Add(s, KeyText("MR_SEARCH_MODEL", mp.search_model));
                Add(s, KeyReal("MR_SEARCH_D_MIN", mp.d_min_search, "{:.2f}"));
                Add(s, KeyReal("MR_SCORE_D_MIN", mp.d_min_score, "{:.2f}"));
                Add(s, KeyText("MR_DECISION", mp.decision));
                if (mp.chosen >= 0)
                {
                    Add(s, KeyText("MR_SPACE_GROUP", mp.candidates[mp.chosen].space_group.xhm()));
                    Add(s, KeyInt("MR_COPIES", mp.candidates[mp.chosen].copies));
                }
                if (mp.hand_check.performed) {
                    const auto &h = mp.hand_check;
                    Add(s, KeyEnum("MR_HAND_CHECK", h.adopted ? "ADOPTED" : "VETOED", {"ADOPTED", "VETOED"}));
                    Add(s, KeyReal("MR_HAND_FIT_SIGMA", h.fit_sigma, "{:+.2f}"));
                    Add(s, KeyBool("MR_ANOMALOUS_INVERTED", h.anomalous_inverted));
                    Add(s, KeyInt("MR_ANOMALOUS_PAIRS", h.anomalous_pairs));
                    if (std::isfinite(h.anomalous_scatterer_mean_sigma))
                        Add(s, KeyReal("MR_ANOMALOUS_SCATTERER_MEAN_SIGMA", h.anomalous_scatterer_mean_sigma,
                                       "{:+.2f}"));
                    if (h.anomalous_inverted)
                        Add(s, KeyText("MR_ANOMALOUS_DEEPEST_SITE",
                                       fmt::format("{} {:.1f}", h.deepest_site, h.deepest_sigma)));
                }
                Add(s, KeyEnum("MR_SEARCH_DEVICE", mp.gpu_search ? "GPU" : "CPU", {"GPU", "CPU"}));
                Add(s, KeyReal("MR_SECONDS", mp.t_model + mp.t_transform + mp.t_rotation + mp.t_translation
                                                              + mp.t_rescore + mp.t_null + mp.t_domains + mp.hand_check.seconds, "{:.2f}"));
                Add(s, Blank());
                ReportEntry e;
                e.kind = ReportEntry::Kind::Table;
                e.table.columns = {"MERGE", "SPACE_GROUP", "VM", "COPIES", "COPIES_LIKELY", "RF_Z", "TF_Z", "LLG_Z", "CLASH",
                                   "R_WORK", "R_FREE", "R_FREE_TWIN", "NULL_SIGMA", "VERDICT"};
                e.table.text_header = "  MERGE                SPACE_GROUP     VM  COPIES  LIKELY   RF_Z   TF_Z  LLG_Z  CLASH  R_WORK  R_FREE  R_FREE_TWIN  NULL_SIGMA  VERDICT\n"
                                      "  -------------------  -----------  -----  ------  ------  -----  -----  -----  -----  ------  ------  -----------  ----------  ----------";
                for (const auto &c : mp.candidates) {
                    const std::string merge = c.merge == 0 ? "MERGE" : "TWIN_SUBGROUP_MERGE";
                    const auto r = [](double v) { return std::isfinite(v) ? fmt::format("{:.3f}", v) : std::string("-"); };
                    e.table.text_rows.push_back(fmt::format(
                            "  {:<19s}  {:<11s}  {:5.2f}  {:6d}  {:6d}  {:5.1f}  {:5.1f}  {:>5s}  {:4.1f}%  {:>6s}  {:>6s}  {:>11s}  {:>10s}  {}",
                            merge, c.space_group.xhm(), c.vm, c.copies, c.copies_likely, c.rf_z, c.tf_z,
                            std::isfinite(c.llg_z) ? fmt::format("{:.1f}", c.llg_z) : std::string("-"),
                            100 * c.clash_fraction, r(c.r_work),
                            r(c.r_free), r(c.r_free_twin), std::isfinite(c.null_sigma) ? fmt::format("{:+.1f}", c.null_sigma) : std::string("-"),
                            c.verdict));
                    std::vector<ReportValue> row;
                    row.push_back(KeyText("", merge).value);
                    row.push_back(KeyText("", c.space_group.xhm()).value);
                    row.push_back(KeyReal("", c.vm, "{:.2f}").value);
                    row.push_back(KeyInt("", c.copies).value);
                    row.push_back(KeyInt("", c.copies_likely).value);
                    row.push_back(KeyReal("", c.rf_z, "{:.1f}").value);
                    row.push_back(KeyReal("", c.tf_z, "{:.1f}").value);
                    row.push_back(KeyReal("", c.llg_z, "{:.1f}").value);
                    row.push_back(KeyReal("", c.clash_fraction, "{:.3f}").value);
                    row.push_back(KeyReal("", c.r_work, "{:.3f}").value);
                    row.push_back(KeyReal("", c.r_free, "{:.3f}").value);
                    row.push_back(KeyReal("", c.r_free_twin, "{:.3f}").value);
                    row.push_back(KeyReal("", c.null_sigma, "{:+.1f}").value);
                    row.push_back(KeyText("", c.verdict).value);
                    e.table.cells.push_back(std::move(row));
                }
                Add(s, std::move(e));
                Add(s, Blank());
                Add(s, Prose(fmt::format(
                        " The model - a prediction trimmed to pLDDT >= 70, or an experimental structure\n"
                        " (MR_MODEL_KIND) - was searched for in every space group each merge\n"
                        " cannot tell apart (rotation function on a 6 deg sampling, translation function, {:.1f}-{:.1f} A),\n"
                        " and the best placements taken through the rigid body; then further copies, one at a time, up to\n"
                        " the largest copy number with a Matthews probability of 1% (COPIES_LIKELY: the most probable),\n"
                        " each with the translation function beside the copies already placed, its peaks ranked by the\n"
                        " likelihood gain of the copy (sigma_A from the pLDDT's coordinate error - 0.67 A for an\n"
                        " experimental structure - its scale refined), kept\n"
                        " where the copy stands out, packs and R-free drops by 0.01. R_WORK and R_FREE are of all COPIES,\n"
                        " to MR_SCORE_D_MIN; TF_Z is the highest of the copies'; LLG_Z the highest Z-score of a copy's refined\n"
                        " likelihood gain over the same copy at random positions, where its TF_Z was below 8. A copy stands\n"
                        " out where TF_Z or LLG_Z is 8 or more. PLACED needs a copy that stands out, at most 5% of the\n"
                        " C-alpha atoms clashing with another copy or a symmetry mate, one copy fitting the cell\n"
                        " (MATTHEWS: Vm below 1.5) and, for the candidate the choice falls on, an R-work at least 3 sd\n"
                        " better than the same copies refitted from random orientations (NULL where it is not; the next\n"
                        " candidate is then taken). The model chooses within a merge where its placed group leads every\n"
                        " other that packs by 0.03 in R-free, and the twin hypothesis' merge where no group of the\n"
                        " answer's merge can hold it at all, or where, on that merge and against its data as twinned by\n"
                        " its law, the model searched for in the subgroup leads the chosen placement read as a crystal\n"
                        " there by 0.03 in R-free (R_FREE_TWIN). A group one copy cannot fit is checked for\n"
                        " packing only, not refined. Where the AlphaFold DB's predicted aligned error sits beside the\n"
                        " model, the prediction is cut into rigid domains (MR_PAE_DOMAINS), residues in none left out;\n"
                        " where the whole model is placed nowhere, each domain is searched by itself, and the domains\n"
                        " placed have to agree (MR_SEARCH_MODEL: what the decision was made with).\n"
                        " The answer's files take the enantiomorph from it - only where model validation of the placed\n"
                        " model accepts it as it accepts a --model's: a fit over its null and an anomalous map at its\n"
                        " atoms that is not inverted (ENANTIOMORPH_VETOED otherwise) - and nothing else; another group it\n"
                        " chooses is written as {}.mtz/.cif with the placed model.",
                        mp.d_max_search, mp.d_min_search,
                        result.model_prior_file_suffix.empty() ? std::string("<prefix>_mr")
                                                               : output_prefix + result.model_prior_file_suffix)));
                Add(s, Prose(fmt::format(
                        " Seconds: model {:.2f}, transform {:.2f}, rotation {:.2f}, translation {:.2f}, rigid body and\n"
                        " R-free {:.2f}, null {:.2f}, PAE domains {:.2f}, hand check {:.3f}.", mp.t_model, mp.t_transform,
                        mp.t_rotation, mp.t_translation, mp.t_rescore, mp.t_null, mp.t_domains, mp.hand_check.seconds), true));
            }
        }
        // The placed model refined (Refinement.h; always, where a model is placed). Keys of their own: R_WORK / R_FREE above stay the
        // unrefined model's.
        if (result.refinement.has_value())
            AddRefinementKeys(s, *result.refinement, output_prefix,
                              AnomalousRow(result, experiment.IsElectronSource()).starts_with("signal present"));
        doc.sections.push_back(std::move(s));
    }

    if (result.cancelled)
        Warn(doc, PathologyCode::CANCELLED,
             fmt::format("Processing was cancelled after {} images - this report describes an "
                         "incomplete run", result.images_processed));

    // ---------------------------------------------------------------- SUMMARY
    // Composed last and written first. Everything it says was decided by the sections above; this is
    // the decide-late step a writer that printed as it went could not take at all.
    {
        for (const auto &w : doc.warnings)
            if (!w.developer_only
                && std::find(doc.pathology_flags.begin(), doc.pathology_flags.end(), w.code)
                   == doc.pathology_flags.end())
                doc.pathology_flags.push_back(w.code);

        const bool user_warnings = std::any_of(doc.warnings.begin(), doc.warnings.end(),
                                               [](const ReportWarning &w) { return !w.developer_only; });
        const bool no_lattice = !result.consensus_cell.has_value();
        if (no_lattice || result.cancelled)
            doc.verdict = "FAILED";
        else if (unusable_merge)
            doc.verdict = "UNUSABLE";
        else if (user_warnings)
            doc.verdict = "WARNINGS";
        else
            doc.verdict = "OK";

        const auto &o = result.merge_statistics.overall;
        const std::string group = result.space_group ? result.space_group->xhm() : std::string("P 1");
        if (result.cancelled)
            doc.verdict_text = fmt::format(
                    "The run was cancelled after {} images - these results describe an incomplete sweep.",
                    result.images_processed);
        else if (no_lattice && result.images_processed == 0)
            doc.verdict_text = "No crystal lattice was found in these frames; nothing was integrated or merged.";
        else if (no_lattice)
            doc.verdict_text = fmt::format(
                    "No crystal lattice was determined from {} images; nothing was integrated or merged.",
                    result.images_processed);
        else if (!merged)
            doc.verdict_text = fmt::format(
                    "Integrated in {}; no merge was performed, so the reflections are in {}_process.h5.",
                    group, output_prefix);
        else {
            doc.verdict_text = fmt::format("Merged to {:.2f} A in {}", o.d_min, group);
            std::string alt;
            if (result.space_group_search.has_value() && result.space_group.has_value())
                for (const auto &a : result.space_group_search->alternatives)
                    if (a.number != result.space_group->number)
                        alt += (alt.empty() ? "" : " or ") + a.xhm();
            if (!alt.empty())
                doc.verdict_text += fmt::format(" (or {}, which these data cannot separate from it)", alt);
            doc.verdict_text += ".";
            if (unusable_merge)
                doc.verdict_text += " The merged data carry no usable signal - the warnings say why,"
                                    " and the written files carry the same problem.";
            else if (!doc.pathology_flags.empty()) {
                std::string f;
                for (const auto &c : doc.pathology_flags)
                    f += (f.empty() ? "" : ", ") + c;
                doc.verdict_text += fmt::format(" {} condition{} attention: {}.",
                                                doc.pathology_flags.size(),
                                                doc.pathology_flags.size() == 1 ? " needs" : "s need",
                                                f);
            } else {
                doc.verdict_text += " No warnings.";
            }
            if (result.other_cell_form && result.other_cell_form->frames > 0)
                doc.verdict_text += fmt::format(" The frames hold a second crystal form, left out of the merge: {}.",
                                                OtherFormHint(*result.other_cell_form));
        }

        ReportSection s;
        s.title = "SUMMARY";
        Add(s, KeyEnum("VERDICT", doc.verdict, {"OK", "WARNINGS", "UNUSABLE", "FAILED"}));
        Add(s, KeyText("VERDICT_TEXT", doc.verdict_text));
        Add(s, Blank());

        // The facts a reader needs before deciding whether to read further, one line each.
        {
            std::string f;
            const auto row = [&](const char *label, const std::string &value) {
                if (!value.empty()) {
                    f += fmt::format("  {:<18} {}\n", label, value);
                    doc.summary_rows.emplace_back(label, value);
                }
            };
            // The pathology rows are also recorded as checks, with their status read off the flags.
            const auto check = [&](const char *label, std::vector<std::string> codes, const std::string &value) {
                ReportCheck c{label, std::move(codes), ReportCheck::Status::Absent, value, {}};
                for (const auto &w : doc.warnings)
                    if (!w.developer_only && std::ranges::find(c.codes, w.code) != c.codes.end()) {
                        c.status = ReportCheck::Status::Present;
                        c.detail += (c.detail.empty() ? "" : "\n") + w.text;
                    }
                doc.checks.push_back(std::move(c));
            };
            const auto checked_row = [&](const char *label, std::vector<std::string> codes, const std::string &value) {
                row(label, value);
                check(label, std::move(codes), value);
            };
            const auto untested = [&](const char *label, std::vector<std::string> codes) {
                doc.checks.push_back({label, std::move(codes), ReportCheck::Status::Undetermined, "not measured", {}});
            };
            {
                // How many images made it through each stage, as counted in sections 1-3.
                std::string images = fmt::format("{} processed", result.images_processed);
                if (result.images_indexed && !rotation)
                    images += fmt::format(", {} indexed", *result.images_indexed);
                if (result.lattices_indexed && !rotation)
                    images += fmt::format(" ({} lattices)", *result.lattices_indexed);
                if (result.images_integrated)
                    images += fmt::format(", {} integrated", *result.images_integrated);
                if (result.has_merge_statistics && !result.merge_statistics.image_merged.empty())
                    images += fmt::format(", {} merged",
                                          std::ranges::count(result.merge_statistics.image_merged, uint8_t{1}));
                row("Images", images);
            }
            if (result.space_group)
                row("Space group", group);
            if (result.consensus_cell)
                row("Unit cell", CellString(*result.consensus_cell));
            if (std::isfinite(result.mosaicity_deg))
                row("Mosaicity", fmt::format("{:.3f} deg (sigma_M, comparable with XDS's REFLECTING_RANGE_E.S.D.; "
                                             "{:.3f}-{:.3f} over 80% of the frames)",
                                             result.mosaicity_deg, result.mosaicity_deg_p10,
                                             result.mosaicity_deg_p90));
            if (!result.indexing_ambiguity_operators.empty())
                row("Indexing choice", fmt::format("alternative indexing {} - one sweep is indexed consistently, "
                                                   "so it matters only against other data: index against those "
                                                   "with -z or --model", result.indexing_ambiguity_operators));
            if (!beam_centre_row.empty())
                checked_row("Beam centre", {PathologyCode::BEAM_CENTRE_OFF}, beam_centre_row);
            else
                untested("Beam centre", {PathologyCode::BEAM_CENTRE_OFF});
            if (!overload_row.empty())
                checked_row("Overloads", {PathologyCode::OVERLOADS}, overload_row);
            else
                untested("Overloads", {PathologyCode::OVERLOADS});
            if (!overlap_row.empty())
                checked_row("Overlaps", {PathologyCode::OVERLAPS}, overlap_row);
            else
                untested("Overlaps", {PathologyCode::OVERLAPS});
            if (!result.powder_measured)
                untested("Powder", {PathologyCode::POWDER_RINGS});
            else if (!result.powder.rings_q_recipA.empty() || result.consensus_cell) {
                const auto &pw = result.powder;
                checked_row("Powder", {PathologyCode::POWDER_RINGS}, pw.rings_q_recipA.empty() ? std::string("no rings detected")
                        : fmt::format("{} rings holding {:.0f}% of the spots found - {} ice ({:.0f}%), {} other "
                                      "({:.0f}%){}", pw.rings_q_recipA.size(), 100.0f * pw.spot_fraction,
                                      pw.ice_ring_count, 100.0f * pw.ice_spot_fraction,
                                      pw.rings_q_recipA.size() - pw.ice_ring_count, 100.0f * pw.non_ice_spot_fraction,
                                      result.powder_excluded_from_indexing ? "; left out of indexing" : ""));
            }
            if (result.ice_ring_score || result.ice_spot_ratio || !result.ice_intensity.rings.empty()) {
                const auto &ii = result.ice_intensity;
                const std::string in_intensities = ii.rings.empty() ? std::string()
                        : ii.Detected() ? fmt::format("; the merged intensities on the rings stand {:.1f} sigma {} their "
                                                      "neighbours", std::fabs(ii.contrast_z),
                                                      ii.contrast_z > 0 ? "above" : "below")
                                        : fmt::format("; {}no ring system in the merged intensities (core-flank contrast "
                                                      "{:+.1f} sigma)", result.ice_rings_detected ? "after that, " : "",
                                                      ii.contrast_z);
                const IceRejected ice_rejected = IceRejectedOf(result);
                checked_row("Ice", {PathologyCode::ICE_RINGS, PathologyCode::ICE_BANDS_REJECTED}, (result.ice_rings_detected
                        ? fmt::format("rings DETECTED: the {:.1f}% of the reflections on them were left out of "
                                      "scaling{}", 100.0 * result.ice_flagged_fraction,
                                      result.ice_ring_verdicts.empty() ? ", kept in the merge"
                                      : ice_rejected.unique == 0 ? ", merged ring by ring, no band rejected"
                                      : fmt::format(", merged ring by ring; {} band{} REJECTED, {} unique reflections{} "
                                                    "not in the merge", ice_rejected.bands,
                                                    ice_rejected.bands == 1 ? "" : "s", ice_rejected.unique,
                                                    ice_rejected.completeness_pct
                                                        ? fmt::format(" ({:.1f}% of the completeness)",
                                                                      *ice_rejected.completeness_pct) : ""))
                        : std::string("no rings detected on the images")) + in_intensities);
            } else
                untested("Ice", {PathologyCode::ICE_RINGS});
            if (result.harmonic.detected)
                checked_row("Beam", {PathologyCode::HARMONIC_CONTAMINATION},
                            fmt::format("higher harmonic INDICATED ({:.0f} % of the unindexed spots "
                                        "are lattice points at lambda/3)", result.harmonic.fraction));
            else if (result.harmonic.superlattice_axis >= 0)
                check("Beam", {PathologyCode::HARMONIC_CONTAMINATION},
                      fmt::format("no higher harmonic indicated: the lambda/3 lattice points among the unindexed spots "
                                  "({:.0f} %) are at a third of an index along {} alone - a tripled axis, not a "
                                  "harmonic (see the cell)", result.harmonic.fraction,
                                  "abc"[result.harmonic.superlattice_axis]));
            else if (result.harmonic.measurable)
                check("Beam", {PathologyCode::HARMONIC_CONTAMINATION}, "no higher harmonic indicated");
            else
                untested("Beam", {PathologyCode::HARMONIC_CONTAMINATION});
            if (result.other_cell_form) {
                const OtherCellForm &f = *result.other_cell_form;
                checked_row("Crystal forms", {PathologyCode::CELL_FORMS}, f.frames == 0 ? std::string("one")
                        : fmt::format("TWO - the other, {:.0f}% of the indexed frames, is left out of the merge; {}",
                                      100.0 * f.frames / f.of, OtherFormHint(f)));
            }
            if (result.leftover_lattices) {
                const auto &c = *result.leftover_lattices;
                const auto strongest = std::ranges::max_element(c.lattices, {}, &LeftoverLattice::intensity_pct);
                checked_row("Multiple lattices", {PathologyCode::MULTIPLE_LATTICES}, strongest == c.lattices.end() ? std::string("none found")
                        : fmt::format("{}{}: {:.0f}% of spot intensity (main lattice {:.0f}%){}",
                                      c.lattices.size() > 1 ? fmt::format("{} further lattices, the strongest: ",
                                                                          c.lattices.size()) : "",
                                      LeftoverLatticeLine(*strongest), strongest->intensity_pct,
                                      c.primary_intensity_pct,
                                      DomainIntensityPct(c) >= MULTIPLE_LATTICES_INTENSITY_PCT
                                              ? " - check the crystal" : ""));
            } else {
                untested("Multiple lattices", {PathologyCode::MULTIPLE_LATTICES});
            }
            if (merged) {
                std::string res = fmt::format("{:.2f} A written", o.d_min);
                if (fitted_resolution)
                    res += fmt::format("; the CC1/2 fall-off is fitted at {:.2f} A", *fitted_resolution);
                row("Resolution", res);
                if (o.possible_unique_reflections > 0) {
                    std::string c = fmt::format("{:.1f} % over the full written range",
                                                100.0 * o.unique_reflections / o.possible_unique_reflections);
                    if (completeness_narrower)
                        c = fmt::format("{:.1f} % to {:.2f} A; {}", completeness_fit.percent,
                                        completeness_fit.d_min, c);
                    checked_row("Completeness", {PathologyCode::LOW_COMPLETENESS}, c);
                }
                std::string sig;
                if (std::isfinite(o.mean_i_over_sigma))
                    sig += fmt::format("I/sigma {:.1f}", o.mean_i_over_sigma);
                if (std::isfinite(o.r_meas))
                    sig += fmt::format("   R_meas {:.1f} %", 100.0 * o.r_meas);
                if (std::isfinite(o.cc_half))
                    sig += fmt::format("   CC1/2 {:.3f}", o.cc_half);
                if (!result.merge_statistics.stills) {   // no ISa on stills (section 3)
                    const bool isa_bootstrapped = std::isfinite(result.error_model_isa_low);
                    const bool isa_bounded = isa_bootstrapped && std::isfinite(result.error_model_isa_high);
                    if (isa_bootstrapped && !isa_bounded)
                        sig += fmt::format("   ISa >= {:.1f}", result.error_model_isa_low);
                    else if (!(isa_bootstrapped || result.error_model_isa_resolved))
                        sig += "   ISa undetermined";
                    else if (result.error_model_isa > 0.0) {
                        sig += fmt::format("   ISa {:.1f}", result.error_model_isa);
                        if (isa_bounded)
                            sig += fmt::format(" ({:.1f}-{:.1f})", result.error_model_isa_low,
                                               result.error_model_isa_high);
                    }
                }
                row("Signal", sig);
                if (const std::string anomalous = AnomalousRow(result, experiment.IsElectronSource()); !anomalous.empty())
                    row("Anomalous", anomalous);
                const auto &an = result.merge_statistics.anisotropy;
                if (an.n_reflections == 0)
                    untested("Anisotropy", {PathologyCode::ANISOTROPY});
                else {
                    const double *lo = nullptr, *hi = nullptr;
                    for (const double *p = an.d_min_axis; p != an.d_min_axis + 3; ++p) {
                        if (!std::isfinite(*p))
                            continue;
                        if (!lo || *p < *lo) lo = p;
                        if (!hi || *p > *hi) hi = p;
                    }
                    const std::string limits = lo && hi && lo != hi
                            ? fmt::format(", d_min {:.2f}-{:.2f} A by direction", *lo, *hi) : std::string();
                    if (an.verdict == AnisotropyVerdict::CannotDetermine)
                        checked_row("Anisotropy", {PathologyCode::ANISOTROPY},
                                    "the tensor cannot be tested on this data set" + limits);
                    else if (an.verdict != AnisotropyVerdict::Detected)
                        checked_row("Anisotropy", {PathologyCode::ANISOTROPY},
                                    "not established above this data set's own noise");
                    else {
                        const char *sev = an.d_min_ratio < ANISOTROPY_LIMIT_RATIO_NOTICEABLE ? "small"
                                        : an.d_min_ratio < ANISOTROPY_LIMIT_RATIO_STRONG ? "noticeable" : "STRONG";
                        const char *by = an.tensor_detected && an.directional_detected
                                         ? "the tensor and the directional limits"
                                         : an.tensor_detected ? "the tensor" : "the directional limits";
                        checked_row("Anisotropy", {PathologyCode::ANISOTROPY},
                                    fmt::format("{}: deltaB {:.1f} A^2{} (established by {})",
                                                sev, an.delta_b, limits, by));
                    }
                }
                if (result.tncs.measurable) {
                    const auto &t = result.tncs;
                    std::string ps;
                    if (!t.undeclared_lattice_translations.empty()) {
                        const auto &v = t.undeclared_lattice_translations.front();
                        const double pct = t.undeclared_lattice_translation_pct.empty()
                                           ? 100.0 : t.undeclared_lattice_translation_pct.front();
                        ps = fmt::format("{} ({:.3f} {:.3f} {:.3f}, Patterson {:.0f}% of origin)",
                                         pct >= LATTICE_TRANSLATION_WORDING_PCT
                                                 ? "undeclared LATTICE translation - check centring and cell"
                                                 : "check: nearly a lattice translation, or a very strong pseudo-translation",
                                         v[0], v[1], v[2], pct);
                    }
                    const char *placed = TncsHandledByModel(result).empty() ? "" : " - the placed model holds the copies";
                    if (t.detected)
                        ps += (ps.empty() ? "" : "; ") + fmt::format(
                                "INDICATED (Patterson peak {:.1f}% of origin, {:.1f} A, intensities modulated {:.1f}x){}",
                                t.peak_percent, t.vector_length_A,
                                t.detected_on_averaged_classes ? t.modulation_averaged : t.modulation, placed);
                    else if (t.suspected)
                        ps += (ps.empty() ? "" : "; ") + fmt::format(
                                "POSSIBLE - Patterson peak {:.1f}% of origin that {} reflections cannot establish{}",
                                t.peak_percent, t.n_reflections, placed);
                    checked_row("Pseudo-symmetry", {PathologyCode::PSEUDO_TRANSLATION, PathologyCode::LATTICE_TRANSLATION},
                                ps.empty() ? std::string("no indication") : ps);
                } else {
                    untested("Pseudo-symmetry", {PathologyCode::PSEUDO_TRANSLATION, PathologyCode::LATTICE_TRANSLATION});
                }
                if (result.twinning.l_test_pairs > 0)
                    checked_row("Twinning", {PathologyCode::TWINNING}, TwinVerdict(result));
                else
                    untested("Twinning", {PathologyCode::TWINNING});
                // Serial stills: the alternative indexing the cell and group admit, resolved on the evidence above,
                // or left mixed in the merge (the INDEXING_AMBIGUITY warning), which reads as a perfect twin by
                // the ambiguity operator.
                if (result.merge_statistics.stills) {
                    const bool mixed = std::any_of(doc.warnings.begin(), doc.warnings.end(), [](const ReportWarning &w) {
                        return w.code == PathologyCode::INDEXING_AMBIGUITY;
                    });
                    if (result.ambiguity_reference_free)
                        checked_row("Indexing ambiguity", {PathologyCode::INDEXING_AMBIGUITY},
                                    StillsAmbiguityEvidence(result));
                    else if (mixed)
                        checked_row("Indexing ambiguity", {PathologyCode::INDEXING_AMBIGUITY},
                                    "UNRESOLVED - the crystals' hands are mixed in this merge, which reads as a "
                                    "perfect twin by the reindex operator; give the space group (-S)");
                }
                if (result.supercell) {
                    const auto &sc = *result.supercell;
                    const std::string doubled = fmt::format(
                            "process also with -C \"{:.2f},{:.2f},{:.2f},{:.2f},{:.2f},{:.2f}\" and compare",
                            sc.doubled_cell.a, sc.doubled_cell.b, sc.doubled_cell.c,
                            sc.doubled_cell.alpha, sc.doubled_cell.beta, sc.doubled_cell.gamma);
                    // Spots of further domains of the crystal can land on the half-integer positions.
                    const bool domains = result.leftover_lattices && DomainIntensityPct(*result.leftover_lattices) >= 5.0;
                    if (!SupercellPossible(sc))
                        checked_row("Supercell", {PathologyCode::SUPERCELL_POSSIBLE}, "no indication");
                    else
                        checked_row("Supercell", {PathologyCode::SUPERCELL_POSSIBLE}, fmt::format("POSSIBLE, check - class {} {} {} holds Bragg-like intensity "
                                                     "(rocking part {:.1f}%); a nearly exact pseudo-translation is described "
                                                     "in either cell{}; {}", sc.h, sc.k, sc.l, sc.rock_pct,
                                                     domains ? ", and the further lattice domains found may put "
                                                               "spots there" : "",
                                                     doubled));
                } else {
                    untested("Supercell", {PathologyCode::SUPERCELL_POSSIBLE});
                }
                const double db = result.merge_statistics.radiation_damage_delta_b;
                if (std::isfinite(db))
                    row("Radiation damage", fmt::format("relative B {:+.2f} A^2 over the sweep", db));
                const auto &sq = result.merge_statistics.sweep_quality;
                if (sq.measured) {
                    const int n_sweep = sq.frames_merged + sq.frames_downgraded + sq.frames_rejected;
                    checked_row("Sweep", {PathologyCode::SWEEP_GAPS}, sq.frames_rejected > 0
                            ? fmt::format("{} of {} frames rejected ({:.1f} deg of {:.1f}), "
                                          "{} degraded range(s)", sq.frames_rejected, n_sweep,
                                          sq.rejected_deg, sq.sweep_deg, sq.ranges.size())
                            : (sq.ranges.empty()
                                   ? fmt::format("no degraded ranges in {:.1f} deg", sq.sweep_deg)
                                   : fmt::format("{} degraded range(s) in {:.1f} deg, none rejected",
                                                 sq.ranges.size(), sq.sweep_deg)));
                } else {
                    untested("Sweep", {PathologyCode::SWEEP_GAPS});
                }
            }
            // What to change at the next collection, after what was found in this one.
            for (const auto &a : advice)
                row("Advice", a.second);
            // A flag no row above stands for is still a pathology that fired: its own check, named
            // after its code, so the checklist never shows less than PATHOLOGY_FLAGS.
            for (const auto &code : doc.pathology_flags)
                if (std::ranges::none_of(doc.checks, [&](const ReportCheck &c) {
                        return std::ranges::find(c.codes, code) != c.codes.end(); })) {
                    std::string label = code;
                    std::ranges::replace(label, '_', ' ');
                    std::transform(label.begin() + 1, label.end(), label.begin() + 1,
                                   [](unsigned char ch) { return std::tolower(ch); });
                    check(label.c_str(), {code}, "");
                    doc.checks.back().text = doc.checks.back().detail.substr(0, doc.checks.back().detail.find('\n'));
                }
            if (!f.empty()) {
                f.pop_back();
                Add(s, Prose(f));
                Add(s, Blank());
            }
        }

        Add(s, KeyInt("WARNING_COUNT", static_cast<int64_t>(
                std::count_if(doc.warnings.begin(), doc.warnings.end(),
                              [](const ReportWarning &w) { return !w.developer_only; }))));
        {
            std::string flags;
            for (const auto &c : doc.pathology_flags)
                flags += (flags.empty() ? "" : " ") + c;
            Add(s, KeyText("PATHOLOGY_FLAGS", flags.empty() ? "NONE" : flags));
        }
        {
            std::string codes;
            for (const auto &a : advice)
                codes += (codes.empty() ? "" : " ") + a.first;
            Add(s, KeyText("ADVICE", codes.empty() ? "NONE" : codes));
        }
        doc.sections.insert(doc.sections.begin() + 1, std::move(s));
    }

    return doc;
}

// -------------------------------------------------------------------------- the text rendering
// Reads only from the document. Nothing here decides what the report SAYS; it decides only how the
// text file looks, which is what makes a second rendering a second function rather than a fork.
// --mode refine: the header, what the input was and what had to be made of it, and the refinement's keys.
ReportDocument BuildRefineReportDocument(const std::string &output_prefix, const std::string &input_file,
                                         const std::string &model_file, const RefineOnlyResult &r,
                                         const RunProvenance &provenance) {
    ReportDocument doc;
    doc.sections.push_back(HeaderSection(output_prefix, input_file, provenance));
    const RefinementResult &rf = r.refinement;
    ReportSection s;
    s.title = "1. REFINEMENT";
    Add(s, KeyText("MODEL_FILE", model_file));
    Add(s, KeyText("SPACE_GROUP", r.space_group));
    Add(s, KeyReal("WAVELENGTH", r.wavelength_A, "{:.5f}"));
    Add(s, KeyInt("REFINE_REFLECTIONS", r.reflections));
    Add(s, KeyInt("REFINE_FREE_REFLECTIONS", r.free_reflections));
    Add(s, KeyBool("REFINE_FRENCH_WILSON", r.french_wilson));
    Add(s, KeyEnum("REFINE_FREE_FLAGS", r.free_flags_generated ? "GENERATED" : "FILE", {"FILE", "GENERATED"}));
    if (!r.free_set_source.empty()) {
        Add(s, KeyEnum("REFINE_FREE_SET_SOURCE", r.free_set_source, {"STATUS", "REMARK3_COUNT", "WORST_FIT"}));
        Add(s, KeyInt("REFINE_FREE_SET_CLASS", r.free_class));
    }
    if (r.d_min_limit > 0)
        Add(s, KeyReal("REFINE_D_MIN_LIMIT", r.d_min_limit, "{:.3f}"));
    AddRefinementKeys(s, rf, output_prefix, false);   // no merge to judge an anomalous signal on
    doc.sections.push_back(std::move(s));
    doc.verdict = rf.ok ? "OK" : "FAILED";
    if (!rf.ok)
        doc.verdict_text = "Refinement did not run: " + rf.failure_reason;
    else if (r.score_only)
        doc.verdict_text = fmt::format("Scored as given, nothing refined: R-work {:.4f}, R-free {:.4f}{}.",
                                       rf.r_work_start, rf.r_free_start,
                                       rf.twinned ? fmt::format(" against the data twinned by {} (fraction {:.3f})",
                                                                rf.twin_law, rf.twin_fraction)
                                                  : std::string());
    else
        doc.verdict_text = fmt::format("Refined: R-work {:.4f}, R-free {:.4f} (as given {:.4f}, {:.4f}).",
                                       rf.restrained ? rf.r_work : rf.r_work_placement,
                                       rf.restrained ? rf.r_free : rf.r_free_placement, rf.r_work_start, rf.r_free_start);
    Add(doc.sections.back(), KeyEnum("VERDICT", doc.verdict, {"OK", "WARNINGS", "UNUSABLE", "FAILED"}));
    Add(doc.sections.back(), KeyText("VERDICT_TEXT", doc.verdict_text));
    doc.summary_rows.push_back({"Refinement", doc.verdict_text});
    return doc;
}

std::string RenderReportText(const ReportDocument &doc, bool developer) {
    std::ostringstream os;
    // Everything that is not a `KEY= value` line and not blank is written as a `#` comment, so a
    // consumer that drops the `#` lines is left with the data alone. Applied here, on whole
    // rendered blocks, so no emitter can forget it.
    const auto comment = [&os](const std::string &text) {
        size_t start = 0;
        while (true) {
            const size_t end = text.find('\n', start);
            const std::string line = text.substr(
                    start, end == std::string::npos ? std::string::npos : end - start);
            if (line.empty())
                os << "\n";
            else
                os << (line[0] == ' ' ? "#" : "# ") << line << "\n";
            if (end == std::string::npos)
                break;
            start = end + 1;
        }
    };
    comment(BANNER);
    comment("  RUGNUX PROCESSING REPORT");
    comment(BANNER);
    os << "\n";
    // Authorship, licence and the acknowledgement open the report rather than close it: a reader
    // who stops after the first screen has still seen who wrote this, what they may do with it,
    // and whose methods it implements.
    comment(RUGNUX_AUTHORSHIP);
    os << "\n";
    comment(RUGNUX_ACKNOWLEDGEMENT);
    os << "\n";
    comment(RUGNUX_REFERENCE);
    os << "\n";

    for (const auto &section : doc.sections) {
        if (section.developer_only && !developer)
            continue;
        // A section whose every entry is developer-only would otherwise print an empty banner.
        const bool any = std::any_of(section.entries.begin(), section.entries.end(),
                                     [&](const ReportEntry &e) {
                                         return developer ? !e.default_only : !e.developer_only;
                                     });
        if (!any)
            continue;
        if (!section.title.empty()) {
            os << "\n";
            comment(BANNER);
            comment("  " + section.title);
            comment(BANNER);
            os << "\n";
        }

        for (const auto &e : section.entries) {
            if ((e.developer_only && !developer) || (e.default_only && developer))
                continue;
            switch (e.kind) {
                case ReportEntry::Kind::Key:
                    os << e.key << "= " << e.value.text << "\n";
                    break;
                case ReportEntry::Kind::Prose:
                    comment(e.prose);
                    break;
                case ReportEntry::Kind::Blank:
                    os << "\n";
                    break;
                case ReportEntry::Kind::Table:
                    comment(e.table.text_header);
                    for (const auto &r : e.table.text_rows)
                        comment(r);
                    break;
            }
        }

        // The warnings belong to the SUMMARY, which is where a reader looks first.
        if (section.title == "SUMMARY") {
            os << "\n";
            size_t shown = 0;
            for (const auto &w : doc.warnings) {
                if (w.developer_only && !developer)
                    continue;
                comment("WARNING: " + w.text);
                ++shown;
            }
            if (shown == 0)
                comment(" (none)");
        }
    }

    os << "\n";
    comment(BANNER);
    comment("  END OF REPORT");
    comment(BANNER);
    return os.str();
}

std::string RenderResultReport(const std::string &output_prefix,
                               const std::string &input_file,
                               const DiffractionExperiment &experiment,
                               const ProcessResult &result,
                               const RunProvenance &provenance) {
    return RenderReportText(
            BuildReportDocument(output_prefix, input_file, experiment, result, provenance),
            provenance.developer);
}
