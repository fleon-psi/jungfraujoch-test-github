// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "MergeAnalyses.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <limits>

#include "spdlog/fmt/fmt.h"

#include "../common/JFJochMath.h"
#include "../image_analysis/indexing/SpindleCuspLoss.h"
#include "../image_analysis/scale_merge/CrystalSetting.h"
#include "../image_analysis/scale_merge/IceRingIntensity.h"
#include "../image_analysis/scale_merge/ReindexAmbiguity.h"
#include "../image_analysis/scale_merge/ScalingResult.h"
#include "../image_analysis/scale_merge/RfreeFlags.h"
#include "../image_analysis/scale_merge/SearchSpaceGroup.h"

// The angle in degrees between one rotation's axis and the goniometer axis, with the rotation's order;
// nullopt for the identity.
std::optional<std::pair<double, int>> AxisAngleToSpindle(const gemmi::Op &op, const CrystalLattice &lattice,
                                                         const Coord &spindle) {
    // Order of the rotation, then project onto its invariant direction by summing its powers:
    // (1/n) sum_k W^k annihilates everything except the axis.
    const gemmi::Op w{op.rot, {0, 0, 0}, op.notation};
    int order = 0;
    gemmi::Op cur = gemmi::Op::identity();
    std::array<std::array<double, 3>, 3> sum{};
    for (int k = 0; k < 6; ++k) {
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                sum[i][j] += static_cast<double>(cur.rot[i][j]) / gemmi::Op::DEN;
        cur = cur.combine(w).wrap();
        ++order;
        if (cur.rot == gemmi::Op::identity().rot)
            break;
    }
    if (order < 2)
        return std::nullopt;
    // Any non-degenerate column of the projector is the axis in fractional direct coordinates.
    for (int c = 0; c < 3; ++c) {
        const Coord axis = lattice.Vec0() * static_cast<float>(sum[0][c])
                         + lattice.Vec1() * static_cast<float>(sum[1][c])
                         + lattice.Vec2() * static_cast<float>(sum[2][c]);
        const double len = axis.Length();
        if (len < 1e-6 * lattice.Vec0().Length())
            continue;
        const double cosang = std::abs((axis * spindle) / (len * spindle.Length()));
        return std::make_pair(std::acos(std::min(1.0, cosang)) * 180.0 / PI, order);
    }
    return std::nullopt;
}

namespace {
    // Angle between the crystal's symmetry axes and the spindle. A rotation sweep never records the
    // reflections whose reciprocal vector lies close to the spindle - the blind cusp - and normally
    // symmetry fills it in from an equivalent elsewhere in reciprocal space. It cannot when a symmetry
    // axis IS the spindle: the cusp then maps onto itself, every reflection in it is equivalent only to
    // other reflections in it, and the hole stays empty however long the sweep runs. Returns the
    // smallest angle in degrees between any proper rotation axis of the space group and the goniometer
    // axis, with the order of the axis that achieves it.
    std::optional<std::pair<double, int>> ClosestSymmetryAxisToSpindle(const gemmi::SpaceGroup &sg,
                                                                      const CrystalLattice &lattice,
                                                                      const Coord &spindle) {
        if (spindle.Length() < 1e-9)
            return std::nullopt;
        std::optional<std::pair<double, int>> best;
        for (const auto &op : sg.operations().derive_symmorphic().sym_ops) {
            if (op.rot == gemmi::Op::identity().rot)
                continue;
            const auto a = AxisAngleToSpindle(op, lattice, spindle);
            if (a.has_value() && (!best.has_value() || a->first < best->first))
                best = a;
        }
        return best;
    }
}

// How the crystal sat on the spindle. Reported always on rotation data (it is a property of
// the mounting, which the user can change). The angle to the nearest symmetry axis is kept
// as a descriptive key, but the WARNING is decided by the exact orbit computation: the old
// any-proper-axis-within-15-deg rule was wrong in both directions - an aligned in-plane
// 2-fold of a dihedral group is repaired by the principal axis, a cubic group is never
// severe in any orientation, and a lone diad PERPENDICULAR to the spindle is severe while
// no axis is anywhere near it.
std::optional<double> SpindleAnalysis(const gemmi::SpaceGroup &sg, const CrystalLattice &lattice, const Coord &spindle,
                                      double wavelength_A, const std::vector<MergedReflection> &merged,
                                      ProcessResult &result, std::ostringstream &stats_text, Logger &logger) {
    std::optional<double> lost;
    const auto closest = ClosestSymmetryAxisToSpindle(sg, lattice, spindle);
    if (closest.has_value()) {
        const auto [angle, order] = *closest;
        result.spindle_symmetry_axis_deg = angle;
        result.spindle_symmetry_axis_order = order;
        stats_text << "Closest symmetry axis to the spindle: " << order << "-fold at "
                   << std::fixed << std::setprecision(1) << angle << " deg\n";
    }

    // The measured resolution of THIS run sets the cone: past merging the question is
    // what these data lost, not what the detector could have reached.
    double d_min = 0;
    for (const auto &r : merged)
        if (std::isfinite(r.d) && r.d > 0 && (d_min == 0 || r.d < d_min))
            d_min = r.d;
    if (const auto loss = SpindleUnrepairedFraction(
            sg, lattice, spindle, wavelength_A, d_min)) {
        result.spindle_lost_unique_fraction = loss->lost_unique_fraction;
        lost = loss->lost_unique_fraction;
        stats_text << "Unique reflections the mounting made unmeasurable: "
                   << std::fixed << std::setprecision(2)
                   << 100.0 * loss->lost_unique_fraction << "% (of the "
                   << std::setprecision(2) << 100.0 * (1.0 - std::cos(loss->theta_max_deg * PI / 180.0))
                   << "% a sweep's blind cone holds at " << std::setprecision(2)
                   << d_min << " A)\n\n";
        // Warn when the point group recovers less than half the cone - the same half
        // that fixes the per-image trigger threshold. The loss is a coherent cap about
        // the spindle direction, which costs a map more than the same percentage lost
        // at random. A cone that holds nothing at the precision the message prints (a short wavelength:
        // electrons) has nothing to lose, whatever fraction of it that is.
        if (loss->cone_fraction >= 0.5 && loss->lost_unique_fraction >= 0.0005) {
            const std::string msg = fmt::format(
                "The mounting makes {:.1f}% of unique reflections unmeasurable: the "
                "measured point group cannot map that part of the sweep's blind cone "
                "onto measured territory, however long the sweep runs. The loss is a "
                "coherent cap about the spindle direction rather than a scatter, so "
                "overall completeness may still look reasonable while the gap sits at "
                "the spindle direction. A second sweep about a different axis, or "
                "re-mounting, recovers it.",
                100.0 * loss->lost_unique_fraction);
            logger.Warning("{}", msg);
            stats_text << "  !! " << msg << "\n\n";
            result.warnings.push_back({PathologyCode::SPINDLE_CAP, msg});
        }
    } else {
        stats_text << "\n";
    }
    return lost;
}

// Indexing-ambiguity (alternative-indexing) advisory. When the lattice metric symmetry exceeds
// the Laue symmetry the crystal can be validly indexed in several hands related by twin-law
// operators. For an obvious merohedral case (P3/P4/P6...) users expect this; but a PSEUDO-merohedral
// metric (e.g. a C2 crystal whose beta makes it pseudo-F-orthorhombic) is easy to miss, so surface it. The
// reindex operator is applied directly to (h,k,l), so its triplet reads as an h,k,l transform.
// Returns the warning paragraph as it went into `stats_text` (empty where there is none), so that a model which then
// settles the ambiguity can withdraw it.
std::string CellGivenDisagreement(const UnitCell &refined, const UnitCell &given) {
    // On the given cell's axes: the relabelling of the refined cell that comes closest to it.
    double length = std::numeric_limits<double>::infinity(), angle = length;
    for (const gemmi::Op &op : UnimodularOperators()) {
        const UnitCell m = CellInBasis(refined, op);
        const double l = 100.0 * std::max({std::fabs(m.a / given.a - 1.0), std::fabs(m.b / given.b - 1.0),
                                           std::fabs(m.c / given.c - 1.0)});
        const double a = std::max({std::fabs(m.alpha - given.alpha), std::fabs(m.beta - given.beta),
                                   std::fabs(m.gamma - given.gamma)});
        if (l + a < length + angle) {
            length = l;
            angle = a;
        }
    }
    if (length <= 1.0 && angle <= 1.0)
        return {};
    return fmt::format(
            "The cell refined from the data is NOT the cell given (-C): given {:.3f} {:.3f} {:.3f} {:.2f} {:.2f} {:.2f}, "
            "refined {:.3f} {:.3f} {:.3f} {:.2f} {:.2f} {:.2f} - on the closest axes {:.1f}% apart in a length and "
            "{:.1f} deg in an angle. The cell given started the refinement; the results carry the refined cell. A "
            "cell off by one factor in every length points at the detector distance or the wavelength of the file "
            "(--detector-distance, --wavelength); otherwise the cell given may not be this crystal's.",
            given.a, given.b, given.c, given.alpha, given.beta, given.gamma,
            refined.a, refined.b, refined.c, refined.alpha, refined.beta, refined.gamma, length, angle);
}

std::string IndexingAmbiguityAdvisory(const std::vector<MergedReflection> &merged, const UnitCell &cell,
                                      const gemmi::SpaceGroup &sg, bool ambiguity_reference, bool rotation,
                                      int nthreads, ProcessResult &result, std::ostringstream &stats_text,
                                      Logger &logger) {
    std::string warning_text;
    const auto twin_ops = ReindexAmbiguityOperators(cell, sg, 2.0);
    if (!twin_ops.empty()) {
        // The merge is folded under the adopted group, and a twin law sends a reflection
        // outside that group's asymmetric unit - so the pairs are formed on the merge
        // expanded to P1 under the group's own operations (each reflection once per
        // operation; the H statistic is a median and the correlation a ratio, so the
        // repetition changes neither).
        std::vector<MergedReflection> expanded;
        const auto expanded_merge = [&]() -> const std::vector<MergedReflection> & {
            if (expanded.empty()) {
                const gemmi::GroupOps ops = sg.operations();
                expanded.reserve(merged.size() * ops.sym_ops.size());
                for (const auto &r : merged)
                    for (const auto &o : ops.sym_ops) {
                        const auto hkl = o.apply_to_hkl({{r.h, r.k, r.l}});
                        MergedReflection e = r;
                        e.h = hkl[0]; e.k = hkl[1]; e.l = hkl[2];
                        expanded.push_back(e);
                    }
            }
            return expanded;
        };
        std::optional<OperatorScorer> law_correlation;
        std::string laws;
        std::string best_law;          // the law whose pairs agree best, and its H
        double best_law_h = 1.0;
        for (const auto &op : twin_ops) {
            // find_twin_laws returns real-space operations; the Miller-index operator is the
            // transpose (an hkl triplet, as TWIN_ZONE and TWIN_LAW print theirs), and the two differ
            // for every law that is not symmetric - a pseudo-merohedral one of a centred lattice,
            // say, whose real-space triplet relates unrelated reflections when read as hkl.
            const std::string t = op.as_hkl().triplet();
            laws += (laws.empty() ? "" : " ; ") + t;
            // What each law reads on the merge: the disagreement H of the reflections it
            // relates (Yeates (1997) Methods Enzymol. 276, 344-358: a twin of fraction a reads
            // (1-2a)/2), their correlation and their intensity-weighted R. 0.5 - H is the
            // fraction only where nothing but twinning makes the pairs agree: the median over
            // the stronger pairs and a pseudo-symmetry along the law both lower H, and
            // untwinned crystals read 0.5 - H up to about 0.25 (measured over the battery).
            // Report-only, so a user sees which law a twin refinement would need.
            gemmi::Mat33 m;
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    m[j][i] = static_cast<double>(op.rot[i][j]) / gemmi::Op::DEN;
            SearchSpaceGroupOptions law_opts;
            law_opts.nthreads = static_cast<size_t>(std::max(1, nthreads));
            if (!law_correlation)
                law_correlation.emplace(expanded_merge(), law_opts);
            if (const auto s = (*law_correlation)(m); s.has_value()) {
                result.twin_law_evidence.push_back(fmt::format(
                        "{}: {} pairs, H {:.3f} (twin fraction {:.2f} if only twinning makes the pairs "
                        "agree; untwinned crystals read up to about 0.25), R {:.3f}, CC {:.3f}",
                        t, s->n_pairs, s->h_stat, std::max(0.0, 0.5 - s->h_stat), s->r_stat, s->cc));
                if (s->h_stat < best_law_h) {
                    best_law_h = s->h_stat;
                    best_law = t;
                }
            } else
                result.twin_law_evidence.push_back(fmt::format("{}: too few pairs to read", t));
        }
        for (const auto &e : result.twin_law_evidence)
            logger.Info("Twin law {}", e);
        // The twin law a refusal identified (above) is the one of these laws whose pairs agree
        // best - a twin law makes its own pairs agree, the lattice's other laws relate unrelated
        // intensities - at the fraction its own H implies, the number TWIN_LAW_n prints for it.
        if (!result.twinning.twin_law_operator.empty() && !best_law.empty()) {
            result.twinning.twin_law_operator = best_law;
            result.twinning.twin_law_fraction = std::max(0.0, 0.5 - best_law_h);
        }
        // A model can resolve it too, but whether it does is only known once the model has
        // been fitted (validation step below), so the warning stands here exactly as in a run
        // without a model, and is withdrawn there if the model's indexing probe decided it.
        if (!ambiguity_reference && rotation) {
            // One sweep has one orientation matrix, so every frame is in the same hand and the
            // merge mixes nothing. The hand is arbitrary, which matters only against other
            // data: the report states it, and it is not a condition of this data set.
            logger.Info("Indexing ambiguity: this cell / space group admits alternative indexing "
                        "(reindex operator(s): {}); one sweep is indexed in one hand, arbitrary "
                        "against other data sets", laws);
            result.indexing_ambiguity_operators = laws;
        } else if (!ambiguity_reference) {
            const std::string msg = fmt::format(
                "Indexing ambiguity: this cell / space group admits alternative indexing "
                "(reindex operator(s): {}). Serial-stills crystals are indexed in one hand at random, "
                "and rugnux makes them consistent from the data only where the space group is given: "
                "here it was determined by the run, so the merge mixes the hands and CC1/2 is degraded. "
                "Giving the space group (-S) resolves it from the data; a reference MTZ (-z) resolves it "
                "against that.", laws);
            logger.Warning("{}", msg);
            warning_text = "  !! " + msg + "\n\n";
            stats_text << warning_text;
            result.warnings.push_back({PathologyCode::INDEXING_AMBIGUITY, msg});
        } else if (result.ambiguity_reference_free_applied) {
            logger.Info("Indexing ambiguity present (reindex operator(s): {}); resolved "
                        "from the data.", laws);
        } else {
            logger.Info("Indexing ambiguity present (reindex operator(s): {}); resolved "
                        "against the supplied reference.", laws);
        }
    }
    return warning_text;
}

std::vector<std::pair<float, float>> MergedISigmaSample(const std::vector<MergedReflection> &merged) {
    std::vector<std::pair<float, float>> out;
    // Stride rather than take the head: the merged list is ordered by hkl, so the first N
    // reflections are one corner of reciprocal space and would not show the intensity range.
    constexpr size_t MAX_POINTS = 4000;
    const size_t n = merged.size();
    const size_t step = std::max<size_t>(1, n / MAX_POINTS);
    out.reserve(std::min(n, MAX_POINTS + 1));
    for (size_t i = 0; i < n; i += step)
        if (std::isfinite(merged[i].I) && std::isfinite(merged[i].sigma)
            && merged[i].sigma > 0.0f)
            out.emplace_back(merged[i].I, merged[i].sigma);
    return out;
}

// Inherit the campaign's shared R-free test set from the reference MTZ (overriding the
// per-hkl hash that the merge assigned), so every dataset flags the same free reflections - but
// only where the merge, now in the reference's frame, is recognisably the same crystal form on
// the same axes. A reference that is not would hand each reflection the flag of an unrelated
// one, and a count of matched indices cannot see that: a permuted orthorhombic cell matches
// nearly every index, each to the wrong reflection.
void MatchReferenceFreeFlags(std::vector<MergedReflection> &merged, const std::vector<MergedReflection> &reference,
                             bool reference_has_free_flags, const gemmi::SpaceGroup &sg, ProcessResult &result,
                             Logger &logger) {
    if (reference.empty() || merged.empty())
        return;
    const auto match = MatchReference(merged, reference, sg);
    result.reference_cc = match.cc;
    result.reference_matched_fraction = match.matched_fraction;
    const bool matches = match.cc >= MIN_REFERENCE_CC
                         && match.matched_fraction >= MIN_REFERENCE_MATCHED_FRACTION;
    if (reference_has_free_flags && matches) {
        const size_t matched = ApplyReferenceFreeFlags(merged, sg,
                                                       reference);
        result.reference_free_flags_inherited = true;
        logger.Info("R-free flags: inherited the reference test set ({} of {} merged reflections "
                    "matched; CC with the reference {:.3f})", matched, merged.size(), match.cc);
    } else if (!matches) {
        const std::string msg = fmt::format(
                "The reference MTZ does not match these data: CC {:.3f} (at least {:.2f} expected) "
                "over {:.0f}% of the merged reflections in its resolution range (at least {:.0f}%). "
                "It is not the same crystal form on the same axes, so {}.",
                match.cc, MIN_REFERENCE_CC, 100.0 * match.matched_fraction,
                100.0 * MIN_REFERENCE_MATCHED_FRACTION,
                reference_has_free_flags
                    ? "its free-R flags were NOT inherited - the merge carries its own test set"
                    : "its scaling and CCref describe a different crystal");
        logger.Warning("{}", msg);
        result.warnings.push_back({PathologyCode::REFERENCE_MISMATCH, msg});
    }
}

// Radiation-damage report (rotation): the per-image scale CC-to-merge and mosaicity across the
// sweep (the per-image scaling the rotation merge already fits, binned by frame = dose). A
// per-image CC that falls, and/or a mosaicity that rises, with frame number is the classic
// radiation-damage signature - a data-quality-vs-dose read complementary to the fitted decay
// correction. The full per-image table is written to <prefix>_plot.txt for detail. Both this
// and the sweep-quality report below are text, so a superseded pass makes neither.
void SweepReports(const std::vector<IntegrationOutcome> &outcomes, const MergeStatistics &statistics,
                  ProcessResult &result, Logger &logger) {
    const auto &outs = outcomes;
    const int nf = static_cast<int>(outs.size());
    constexpr int nb = 10;
    std::array<double, nb> cc_sum{}, mos_sum{};
    std::array<int, nb> cc_n{}, mos_n{};
    for (int f = 0; f < nf; ++f) {
        const int b = nf > 1 ? std::min(nb - 1, f * nb / nf) : 0;
        if (outs[f].image_scale_cc && std::isfinite(*outs[f].image_scale_cc)) {
            cc_sum[b] += *outs[f].image_scale_cc; cc_n[b]++;
        }
        if (outs[f].mosaicity_deg && std::isfinite(*outs[f].mosaicity_deg)) {
            mos_sum[b] += *outs[f].mosaicity_deg; mos_n[b]++;
        }
    }
    int tot = 0;
    for (int n : cc_n) tot += n;
    if (tot >= 20) {
        std::ostringstream os;
        os << fmt::format("Radiation-damage report (per-image scale over {} frames):\n", nf);
        os << "     dose        <CC to merge>   <mosaicity deg>\n";
        for (int b = 0; b < nb; ++b) {
            if (cc_n[b] == 0 && mos_n[b] == 0) continue;
            os << fmt::format("     {:3d}-{:3d}%        {:>7}         {:>7}\n", b * 10, (b + 1) * 10,
                              cc_n[b] ? fmt::format("{:.3f}", cc_sum[b] / cc_n[b]) : std::string("-"),
                              mos_n[b] ? fmt::format("{:.3f}", mos_sum[b] / mos_n[b]) : std::string("-"));
        }
        if (cc_n[0] > 0 && cc_n[nb - 1] > 0) {
            const double cc0 = cc_sum[0] / cc_n[0], cc9 = cc_sum[nb - 1] / cc_n[nb - 1];
            os << fmt::format("   => per-image CC to merge {:.3f} (first 10%) -> {:.3f} (last 10%){}",
                              cc0, cc9,
                              cc9 < cc0 - 0.05 ? "  (falling: radiation damage / crystal decay)" : "");
        }
        // Relative B-factor across the sweep (measured before any decay correction, against the
        // low-dose start): the resolution-dependent complement to the CC/mosaicity read above.
        // Radiation damage fades the high-resolution intensity, so only a POSITIVE change is dose.
        // A curve no straight line describes gets no first->last number at all, and a batch whose
        // data could not measure one prints "-" rather than a value.
        if (!statistics.radiation_damage_b_batch.empty()) {
            if (std::isfinite(statistics.radiation_damage_delta_b))
                os << fmt::format("\n   => relative B-factor change over run = {:+.2f} A^2 (first->last){}",
                                  statistics.radiation_damage_delta_b,
                                  statistics.radiation_damage_delta_b > 5.0
                                      ? "  (significant dose-dependent scaling: radiation damage)" : "");
            else
                os << "\n   => relative B-factor: the per-batch curve below is not a trend, so no "
                      "first->last number describes it - dose does not come back, so whatever moved "
                      "here was not dose; see the sweep-quality report";
            os << fmt::format("\n      per-batch relative-B (A^2, {:.0f} deg/batch):",
                              statistics.radiation_damage_batch_deg);
            for (float bb : statistics.radiation_damage_b_batch)
                os << (std::isfinite(bb) ? fmt::format(" {:.1f}", bb) : std::string(" -"));
        }
        logger.Info("{}", os.str());
        result.radiation_damage_text = os.str();
    }

    // Sweep-quality report: the stretches of the sweep over which the crystal delivered much
    // less than the rest of the run, what each one looks like, what became of it and what
    // keeping it costs the merged intensities. Frame numbers are processed-image ordinals,
    // inclusive, as in <prefix>_plot.txt.
    const auto &sq = statistics.sweep_quality;
    if (sq.measured) {
        const int n_sweep = sq.frames_merged + sq.frames_downgraded + sq.frames_rejected;
        auto pct = [&](int n) { return n_sweep > 0 ? 100.0 * n / n_sweep : 0.0; };
        std::ostringstream os;
        os << fmt::format("Sweep quality over {:.0f} deg (per-image scale with the incident flux, "
                          "which varied {:.2f}x, already divided out):\n",
                          sq.sweep_deg, sq.flux_peak_to_trough);
        os << fmt::format("     {} frames: {} merged ({:.1f}%), {} downgraded ({:.1f}%), "
                          "{} rejected ({:.1f}%, {:.1f} deg)\n",
                          n_sweep, sq.frames_merged, pct(sq.frames_merged),
                          sq.frames_downgraded, pct(sq.frames_downgraded),
                          sq.frames_rejected, pct(sq.frames_rejected), sq.rejected_deg);
        if (sq.ranges.empty()) {
            os << "     no stretch of the sweep is materially worse than the run";
        } else {
            os << "     frames              rotation  diagnosis        severity scale    CC indexed  disposition  dCC1/2\n";
            for (const auto &r : sq.ranges)
                os << fmt::format("     {:<17s} {:6.1f} deg  {:<16s}    {:5.2f} {:5.2f} {:5.2f}   {:4.0f}%  {:<11s}  {}\n",
                                  fmt::format("{}-{}", r.first_image, r.last_image), r.rotation_deg,
                                  SweepQualityReasonText(r.reason), r.severity, r.mean_relative_scale,
                                  r.mean_relative_cc, 100.0 * r.indexed_fraction,
                                  FrameDispositionCode(r.disposition),
                                  std::isfinite(r.delta_cc_half)
                                          ? fmt::format("{:+.4f} +/- {:.4f}", r.delta_cc_half,
                                                        r.delta_cc_half_se)
                                          : std::string("-"));
            os << "   => severity is the fraction of the run's typical diffracting power missing "
                  "over the range; dCC1/2 is what keeping it costs the merged intensities";
            if (sq.modulation_peak_to_trough >= 1.05f)
                os << fmt::format("\n   => once-per-revolution modulation of the per-image scale: "
                                  "{:.1f}x peak to trough", sq.modulation_peak_to_trough);
        }
        if (!sq.delta_cc_half_batch.empty()) {
            os << fmt::format("\n   => delta-CC1/2 per {:.0f} deg:", sq.delta_cc_half_batch_deg);
            for (float d : sq.delta_cc_half_batch)
                os << (std::isfinite(d) ? fmt::format(" {:+.3f}", d) : std::string(" -"));
        }
        logger.Info("{}", os.str());
    }
}

void LogCellEsd(const CellEsd &e, Logger &logger) {
    logger.Info("Cell e.s.d.s from {} observations of {} reflections: {:.5f} {:.5f} {:.5f} {:.4f} {:.4f} {:.4f}"
                " (least squares, the distance free, {:.5f} {:.5f} {:.5f} {:.4f} {:.4f} {:.4f}, {} frame blocks);"
                " the spacings put the detector {:+.4f} +- {:.4f} % from the distance integrated at",
                e.observations, e.reflections, e.esd[0], e.esd[1], e.esd[2], e.esd[3], e.esd[4], e.esd[5],
                e.esd_lsq[0], e.esd_lsq[1], e.esd_lsq[2], e.esd_lsq[3], e.esd_lsq[4], e.esd_lsq[5],
                e.blocks, 100.0 * e.distance_rel, 100.0 * e.distance_rel_esd);
}

// What a rotation merge leaves in the report: its error model, resolution fits, scaling convergence and sweep segments,
// and, for the merge that is written (not `for_search`), the ice rings' verdicts and the ice in its intensities.
void RecordRotationMerge(const std::string &label, bool for_search, const RotationScaleMerge::Result &r,
                         ProcessResult &result, Logger &logger) {
    result.error_model_isa = r.isa;
    result.error_model_isa_asymptotic = r.isa_asymptotic;
    result.error_model_isa_resolved = r.isa_resolved;
    result.error_model_isa_low = r.isa_low;
    result.error_model_isa_high = r.isa_high;
    if (r.resolution_fit_A) result.resolution_fit_A = r.resolution_fit_A;
    if (r.resolution_fit_plain_A) result.resolution_fit_plain_A = r.resolution_fit_plain_A;
    if (r.resolution_cut_plain_A) result.resolution_cut_plain_A = r.resolution_cut_plain_A;
    result.error_model_a = r.error_model_a;
    result.error_model_b = r.error_model_b;
    result.scaling_iterations_partials = r.scaling_iterations_partials;
    result.scaling_iterations_fulls = r.scaling_iterations_fulls;
    result.scaling_converged = r.scaling_converged;
    result.segment_results.clear();
    for (const auto &seg : r.segments)
        result.segment_results.push_back({seg.scale, seg.relative_b, seg.dose_rank, seg.isa});
    result.segment_decay_model = r.segment_decay_model;
    if (!for_search) {
        result.ice_ring_verdicts = r.ice_ring_verdicts;
        result.ice_intensity = MeasureIceRingIntensity(r.merged);
        if (result.ice_intensity.Detected())
            logger.Info("Ice in the merged intensities ({}): the ring cores stand {} the reflections beside "
                        "them as a ring would, {:.1f} sigma over {} rings{}", label,
                        result.ice_intensity.contrast_z > 0 ? "above" : "below",
                        std::fabs(result.ice_intensity.contrast_z), result.ice_intensity.n_rings,
                        result.ice_rings_detected ? "" : " - the images' profile and spots showed none");
    }
}

void MosaicitySummary(const std::vector<IntegrationOutcome> &outcomes, ProcessResult &result) {
    std::vector<float> mos;
    for (const float m : ScalingResult(outcomes).mosaicity_deg)
        if (std::isfinite(m))
            mos.push_back(m);
    if (!mos.empty()) {
        std::ranges::sort(mos);
        result.mosaicity_deg = mos[mos.size() / 2];
        result.mosaicity_deg_p10 = mos[mos.size() / 10];
        result.mosaicity_deg_p90 = mos[mos.size() * 9 / 10];
    }
}
