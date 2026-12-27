// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "RugnuxRefine.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>

#include "gemmi/symmetry.hpp"

#include "../common/UnitCell.h"
#include "../image_analysis/scale_merge/FrenchWilson.h"
#include "../image_analysis/scale_merge/RfreeFlags.h"
#include "../image_analysis/structure_refinement/ModelValidation.h"   // SameIntensities

namespace {

// The test set of a structure-factor mmCIF whose free flags are classes (0-19): the file marks one (_refln.status
// 'f', or flag 0), but that mark is the archive's reading of the flags and is not always the class the depositors'
// refinement held out. The model as given tells: it fits worst the class it was not refined against, and the
// test-set count its file records (REMARK 3 FREE R VALUE TEST SET COUNT, _refine.ls_number_reflns_R_free) is that
// class's count within the refinement's resolution range. The count alone does not single a class out (of 20 classes
// of about the same size another often has it too, or the marked one is off by a reflection or two), so the mark is
// kept ("STATUS") where the model fits it worst or the count is nearest it. Else the class the model fits worst is
// taken where the count is nearest it ("REMARK3_COUNT"), or where it is above the marked one by more than twice the
// scatter of the R of the other classes, so that the marked class is fitted like a working one ("WORST_FIT"; the
// model file gives no count, or the count points nowhere). `class_of`: the class of each reflection of the file; `counts`: per class, its reflections within that range.
void ChooseFreeClass(std::vector<MergedReflection> &refl, const std::map<gemmi::Miller, int> &class_of,
                     const std::map<int, int> &counts, double d_hi, double d_lo, const gemmi::Structure &model, const gemmi::UnitCell &cell,
                     const gemmi::SpaceGroup &sg, double wavelength_A, const RefinementSettings &settings,
                     Logger &logger, RefineOnlyResult &out) {
    std::vector<int> cls(refl.size(), -1);
    for (size_t i = 0; i < refl.size(); i++)
        if (const auto c = class_of.find({{refl[i].h, refl[i].k, refl[i].l}}); c != class_of.end())
            cls[i] = c->second;
    // the class the file marks: that of most reflections flagged free
    std::map<int, int> flagged;
    for (size_t i = 0; i < refl.size(); i++)
        if (refl[i].rfree_flag && cls[i] >= 0)
            flagged[cls[i]]++;
    int marked = -1;
    for (const auto &[c, n] : flagged)
        if (marked < 0 || n > flagged[marked])
            marked = c;

    // the model as given, scored against these flags: R per class
    RefinementSettings score = settings;
    score.score_only = true;
    score.twin = false;
    score.solvent = false;
    logger.Info("Refinement input: the free flags are {} classes; the model as given scored on each", counts.size());
    const RefinementResult s = RefineModel(model, refl, cell, sg, wavelength_A, logger, score);
    if (!s.ok)
        return;
    const gemmi::GroupOps gops = sg.operations();
    const gemmi::ReciprocalAsu asu(&sg);
    auto in_asu = [&](gemmi::Miller h) { return asu.is_in(h) ? h : asu.to_asu(h, gops).first; };
    std::map<gemmi::Miller, float> fmodel;
    for (size_t m = 0; m < s.score_start.hkl.size(); m++)
        fmodel[in_asu(s.score_start.hkl[m])] =
                s.score_start.k_total[m] * std::abs(s.score_start.fcalc[m] + s.score_start.fmask[m]);
    std::map<int, std::array<double, 2>> sums;   // class: sum |Fo - |Fmodel||, sum Fo
    for (size_t i = 0; i < refl.size(); i++) {
        const auto f = fmodel.find(in_asu({{refl[i].h, refl[i].k, refl[i].l}}));
        if (cls[i] < 0 || f == fmodel.end() || refl[i].d < d_hi || refl[i].d > d_lo)
            continue;
        sums[cls[i]][0] += std::fabs(refl[i].F - f->second);
        sums[cls[i]][1] += refl[i].F;
    }
    int worst = -1;
    std::map<int, double> r;
    for (const auto &[c, v] : sums) {
        r[c] = v[1] > 0 ? v[0] / v[1] : 0;
        if (worst < 0 || r[c] > r[worst])
            worst = c;
    }

    // the classes whose count is nearest the model file's
    const int n_test = model.meta.refinement.empty() ? -1 : model.meta.refinement[0].rfree_set_count;
    std::vector<int> nearest;
    if (n_test > 0) {
        int best = -1;
        for (const auto &[c, n] : counts) {
            const int dist = std::abs(n - n_test);
            if (best < 0 || dist < best) {
                best = dist;
                nearest.clear();
            }
            if (dist == best)
                nearest.push_back(c);
        }
    }
    auto is_nearest = [&](int c) { return std::find(nearest.begin(), nearest.end(), c) != nearest.end(); };

    // the scatter of the classes but the worst: how much a class the model was refined against varies
    double mean = 0, var = 0;
    for (const auto &[c, v] : r)
        if (c != worst)
            mean += v / static_cast<double>(r.size() - 1);
    for (const auto &[c, v] : r)
        if (c != worst)
            var += (v - mean) * (v - mean) / static_cast<double>(r.size() - 2);
    const double scatter = std::sqrt(var);
    const bool fitted_like_work = r.count(marked) > 0 && r[worst] - r[marked] > 2 * scatter;

    int chosen = marked;
    out.free_set_source = "STATUS";
    if (worst != marked && !is_nearest(marked) && (is_nearest(worst) || fitted_like_work)) {
        chosen = worst;
        out.free_set_source = is_nearest(worst) ? "REMARK3_COUNT" : "WORST_FIT";
    }
    out.free_class = chosen;

    std::string by_class, near;
    for (const auto &[c, v] : r)
        by_class += fmt::format("{}{} {:.3f}", by_class.empty() ? "" : ", ", c, v);
    for (int c : nearest)
        near += fmt::format("{}{}", near.empty() ? "" : ", ", c);
    logger.Info("Refinement input: R as given by free-flag class: {}; the file marks class {}, the model fits class {} "
                "worst ({:.1f} times the scatter {:.4f} of the others above the marked one){} -> class {} is the test "
                "set ({})", by_class, marked, worst, scatter > 0 ? (r[worst] - r[marked]) / scatter : 0.0, scatter,
                n_test > 0 ? fmt::format(", the model file's test-set count {} is nearest class {}", n_test, near)
                           : std::string(", the model file gives no test-set count"),
                chosen, out.free_set_source);
    if (chosen != marked)
        for (size_t i = 0; i < refl.size(); i++)
            refl[i].rfree_flag = cls[i] == chosen;
}

}  // namespace

RefineOnlyResult RunRefineOnly(RugnuxReflections data, const gemmi::Structure &model, double d_min_limit,
                               const RefinementSettings &settings, Logger &logger) {
    RefineOnlyResult out;
    out.d_min_limit = d_min_limit;
    out.score_only = settings.score_only;
    const gemmi::SpaceGroup *sg = gemmi::find_spacegroup_by_name(data.space_group);
    if (sg == nullptr) {
        out.refinement.failure_reason = "unknown space group " + data.space_group;
        return out;
    }
    // A file labelled with the other group of a pair the intensities cannot separate (I23 for an I2(1)3
    // model, P4(1) for a P4(3) one) describes the model's group just as well, and the screws are the model's.
    if (const gemmi::SpaceGroup *msg = model.find_spacegroup();
        msg != nullptr && msg->number != sg->number && SameIntensities(*sg, *msg)) {
        logger.Info("The model names space group {}, the data {}, which the intensities cannot tell apart: "
                    "refined in the model's", msg->xhm(), sg->xhm());
        sg = msg;
    }
    out.space_group = sg->xhm();
    out.wavelength_A = data.wavelength_A > 0 ? data.wavelength_A : 1.0;
    std::vector<MergedReflection> &refl = data.reflections;
    // free-flag classes, by reflection, and the reflections of each within the resolution range the model file
    // records its refinement to, counted before any limit here
    std::map<gemmi::Miller, int> class_of;
    std::map<int, int> class_counts;
    double d_hi = 0, d_lo = INFINITY;
    if (!data.free_column.empty() && data.free_class.size() == refl.size()) {
        if (!model.meta.refinement.empty()) {
            const gemmi::RefinementInfo &ri = model.meta.refinement[0];
            if (std::isfinite(ri.resolution_high) && ri.resolution_high > 0)
                d_hi = ri.resolution_high - 1e-3;
            if (std::isfinite(ri.resolution_low) && ri.resolution_low > 0)
                d_lo = ri.resolution_low + 1e-3;
        }
        for (size_t i = 0; i < refl.size(); i++)
            if (data.free_class[i] >= 0) {
                class_of[{{refl[i].h, refl[i].k, refl[i].l}}] = data.free_class[i];
                if (refl[i].d >= d_hi && refl[i].d <= d_lo)
                    class_counts[data.free_class[i]]++;
            }
    }
    if (d_min_limit > 0)
        std::erase_if(refl, [&](const MergedReflection &r) { return r.d < d_min_limit; });
    if (!data.amplitudes) {
        FrenchWilsonOptions fw;
        fw.num_threads = static_cast<int>(settings.nthreads);
        ApplyFrenchWilson(refl, *sg, fw);
        out.french_wilson = true;
    }
    std::erase_if(refl, [](const MergedReflection &r) { return !std::isfinite(r.F); });
    if (data.free_column.empty()) {
        const UnitCell cell{static_cast<float>(data.cell.a), static_cast<float>(data.cell.b),
                            static_cast<float>(data.cell.c), static_cast<float>(data.cell.alpha),
                            static_cast<float>(data.cell.beta), static_cast<float>(data.cell.gamma)};
        AssignRfreeFlags(refl, *sg, 0.05, 500, cell, settings.nthreads);
        out.free_flags_generated = true;
    }
    out.reflections = static_cast<int>(refl.size());
    for (const MergedReflection &r : refl)
        out.free_reflections += r.rfree_flag;
    logger.Info("Refinement input: {} ({}), {} {} in {}, {} free ({}){}", data.name, data.source, refl.size(),
                data.amplitudes ? "amplitudes " + data.value_column
                                : "amplitudes by French-Wilson from " + data.value_column,
                out.space_group, out.free_reflections,
                out.free_flags_generated ? "drawn here, the file has no free set" : "column " + data.free_column,
                d_min_limit > 0 ? fmt::format(", to {:.2f} A", d_min_limit) : std::string());
    // (a model whose group is a subgroup of the data's is refined in its own, RefineModel)
    if (const gemmi::SpaceGroup *msg = model.find_spacegroup();
        msg != nullptr && msg->number != sg->number && !ProperSubgroup(msg->operations(), sg->operations()))
        logger.Warning("The model names space group {}, the data {}: refined in the data's", msg->xhm(), sg->xhm());
    try {
        gemmi::Structure st = model;
        const size_t chains = st.models.empty() ? 0 : st.models[0].chains.size();
        ExpandStrictNcs(st);
        if (!st.models.empty() && st.models[0].chains.size() != chains)
            logger.Info("The model's strict-NCS operators generate the rest of the asymmetric unit: {} chains -> {}",
                        chains, st.models[0].chains.size());
        if (class_counts.size() > 2) {
            ChooseFreeClass(refl, class_of, class_counts, d_hi, d_lo, st, data.cell, *sg, out.wavelength_A, settings,
                            logger, out);
            out.free_reflections = 0;
            for (const MergedReflection &r : refl)
                out.free_reflections += r.rfree_flag;
        }
        // the model has most likely been refined against every reflection of a free set drawn here
        RefinementSettings refine = settings;
        refine.as_given_competes = !out.free_flags_generated;
        out.refinement = RefineModel(st, refl, data.cell, *sg, out.wavelength_A, logger, refine);
        if (!out.refinement.space_group.empty())
            out.space_group = out.refinement.space_group;
    } catch (const std::exception &e) {
        out.refinement = RefinementResult();
        out.refinement.failure_reason = std::string("refinement failed: ") + e.what();
    }
    return out;
}
