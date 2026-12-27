// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <cstdlib>
#include "Rugnux.h"
#include "ModelStep.h"
#include "ModelStage.h"
#include "MergeAnalyses.h"
#include "../image_analysis/structure_refinement/ModelValidation.h"
#include "../image_analysis/bragg_integration/SpotWidth.h"
#include "../image_analysis/bragg_integration/SpotFootprint.h"
#include "../image_analysis/bragg_integration/BraggStencil.h"   // BRAGG_FOOTPRINT_NSIGMA
#include "../image_analysis/hot_pixels/HotPixels.h"
#include "../image_analysis/SensorAbsorption.h"
#include "DiagnosticOutput.h"
#include "RugnuxFirstPass.h"
#include "RugnuxSplit.h"
#include "ResultReport.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <numbers>
#include <cmath>
#include <condition_variable>
#include <deque>
#include <list>
#include <cstring>
#include <functional>
#include <future>
#include <mutex>
#include <numeric>
#include <map>
#include <set>
#include <sstream>
#include <thread>

#include "../reader/JFJochHDF5Reader.h"
#include "../common/JFJochMath.h"
#include "../common/ParallelFor.h"
#include "../common/HostMemory.h"
#include "../common/Logger.h"
#include "../common/AzimuthalIntegrationMapping.h"
#include "../common/AzimuthalIntegrationProfile.h"
#include "../common/CUDAWrapper.h"
#include "../common/JFJochException.h"
#include "../common/time_utc.h"
#include "../image_analysis/MXAnalysisWithoutFPGA.h"
#include "../image_analysis/beam_stop/ShadowFinder.h"
#include "../image_analysis/IndexAndRefine.h"
#include "../image_analysis/indexing/AnalyzeIndexing.h"
#include "../image_analysis/indexing/HarmonicContamination.h"
#include "../image_analysis/geom_refinement/BeamCenterFFT.h"
#include "../image_analysis/geom_refinement/BeamCenterFromBackground.h"
#include "../image_analysis/geom_refinement/GeometryRefiner.h"
#include "../image_analysis/indexing/IndexerThreadPool.h"
#include "../image_analysis/spot_finding/ImageSpotFinderCPU.h"
#include "../image_analysis/spot_finding/SpotUtils.h"
#include "gemmi/twin.hpp"
#include "../image_analysis/azint/AzIntEngineCPU.h"
#include "../image_analysis/image_preprocessing/ImagePreprocessorCPU.h"
#include "../image_analysis/image_preprocessing/ImagePreprocessorBuffer.h"
#ifdef JFJOCH_USE_CUDA
#include "../image_analysis/image_preprocessing/ImagePreprocessorGPU.h"
#include "../image_analysis/image_preprocessing/ImagePreprocessorBufferGPU.h"
#include "../image_analysis/spot_finding/AdaptiveSpotFinderGPU.h"
#endif
#include "../image_analysis/scale_merge/Merge.h"
#include "../image_analysis/scale_merge/RfreeFlags.h"
#include "../image_analysis/scale_merge/RotationScaleMerge.h"
#include "../image_analysis/scale_merge/RockingWidthChoice.h"
#include "../image_analysis/scale_merge/ResolutionCutoff.h"
#include "../image_analysis/scale_merge/ReindexAmbiguity.h"
#include "../image_analysis/scale_merge/ScalingResult.h"
#include "../image_analysis/scale_merge/SearchSpaceGroup.h"
#include "../image_analysis/geom_refinement/PostRefine.h"
#include "../image_analysis/lattice_search/LatticeSearch.h"
#include "../image_analysis/lattice_search/LePageLattice.h"
#include "../image_analysis/scale_merge/AnisotropyAnalysis.h"
#include "../image_analysis/scale_merge/FrenchWilson.h"
#include "../image_analysis/scale_merge/TwinningAnalysis.h"
#include "../image_analysis/scale_merge/TranslationalNCS.h"
#include "../image_analysis/scale_merge/HKLKey.h"
#include "../image_analysis/scale_merge/ScaleOnTheFly.h"
#include "../image_analysis/scale_merge/StillsObservationStore.h"
#include "../image_analysis/scale_merge/StillsPartialityRefine.h"
#include "../image_analysis/scale_merge/SublatticeRelabel.h"
#include "../image_analysis/scale_merge/ReferenceFreeReindex.h"
#include "../image_analysis/WriteReflections.h"
#include "../image_analysis/bragg_integration/CalcISigma.h"
#include "../common/Definitions.h"
#include "../common/CorrelationCoefficient.h"
#include <array>
#include <map>
#include "RugnuxPipeline.h"
#include "../image_analysis/scale_merge/CellPopulation.h"

using namespace rugnux_internal;

// Declared in RugnuxSplit.h, as HalvesOf below; defined here because the merge in this library needs them and
// RugnuxSplit.cpp is in JFJochRugnuxOutput, which links this library, not the other way round.
std::vector<int32_t> GroupsOfProcessed(const std::vector<int32_t> &group, int64_t start, int64_t stride, size_t count) {
    std::vector<int32_t> out(count, -1);
    for (size_t i = 0; i < count; i++) {
        const int64_t n = start + static_cast<int64_t>(i) * stride;
        if (n < static_cast<int64_t>(group.size()))
            out[i] = group[n];
    }
    return out;
}

std::vector<int32_t> HalvesOf(const std::vector<int32_t> &group, int32_t g) {
    std::vector<int32_t> out(group.size(), -1);
    int32_t next = 0;
    for (size_t i = 0; i < group.size(); i++)
        if (group[i] == g) {
            out[i] = next;
            next = 1 - next;
        }
    return out;
}

namespace {
    // Whether rocking width w is merged as a hypothesis beside the single one (merge_widths): a width the fit could
    // not tell from one before it is that width, and is not merged.
    bool RockingWidthCandidate(const std::vector<RockingWidthModel> &widths, int w) {
        return std::none_of(widths.begin(), widths.begin() + w, [&](const RockingWidthModel &m) {
            return m.kappa == widths[w].kappa && m.rlp_sigma_recipA == widths[w].rlp_sigma_recipA; });
    }

    // The space-group search's resolution cut on a P1 merge: where the best non-increasing fit of its
    // thin-shell <I/sigma> drops under 1 (0: no cut). See the search below.
    double SearchCut(const std::vector<MergedReflection> &merged) {
        double d_min_search = 0.0;
        std::vector<std::pair<float, float>> rs;   // (d, I/sigma) over the full P1 merge
        rs.reserve(merged.size());
        for (const auto &m : merged)
            if (std::isfinite(m.I) && std::isfinite(m.sigma) && m.sigma > 0.0f &&
                std::isfinite(m.d) && m.d > 0.0f)
                rs.emplace_back(m.d, m.I / m.sigma);
        if (rs.size() >= 400) {
            std::sort(rs.begin(), rs.end(),
                      [](const auto &a, const auto &b) { return a.first > b.first; });   // low -> high res
            const int bins = std::clamp(static_cast<int>(rs.size() / 100), 1, 40);
            const size_t per = (rs.size() + bins - 1) / static_cast<size_t>(bins);
            // The shell means, then their best NON-INCREASING fit (pool adjacent violators, weighted
            // by shell size). The cut is where the FIT drops under 1, not where the first shell
            // does: on a merge whose <I/sigma> is flat near 1 - its ISa has collapsed - the first
            // single shell to dip under 1 is a coin toss that moved the cut from 0.85 to 1.19 A
            // between two compiler flags on one crystal, and the coarser cut left its glide zones
            // too few absences to be judged. The fit moves by as much as its input does.
            std::vector<double> mean, weight;
            for (size_t lo = 0; lo < rs.size(); lo += per) {
                const size_t hi = std::min(rs.size(), lo + per);
                double sum = 0.0;
                for (size_t j = lo; j < hi; ++j) sum += rs[j].second;
                mean.push_back(sum / static_cast<double>(hi - lo));
                weight.push_back(static_cast<double>(hi - lo));
            }
            std::vector<double> block_mean, block_weight;
            std::vector<size_t> block_size;
            for (size_t b = 0; b < mean.size(); ++b) {
                block_mean.push_back(mean[b]); block_weight.push_back(weight[b]); block_size.push_back(1);
                while (block_mean.size() > 1 && block_mean[block_mean.size() - 2] < block_mean.back()) {
                    const size_t k = block_mean.size() - 1;
                    const double w = block_weight[k - 1] + block_weight[k];
                    block_mean[k - 1] = (block_mean[k - 1] * block_weight[k - 1] + block_mean[k] * block_weight[k]) / w;
                    block_weight[k - 1] = w;
                    block_size[k - 1] += block_size[k];
                    block_mean.pop_back(); block_weight.pop_back(); block_size.pop_back();
                }
            }
            std::vector<double> fit;
            for (size_t k = 0; k < block_mean.size(); ++k)
                fit.insert(fit.end(), block_size[k], block_mean[k]);
            for (size_t b = 0; b < fit.size(); ++b) {
                const size_t lo = b * per;
                if (fit[b] < 1.0) {
                    // Cut the noise-dominated high-res shells. When even the lowest-res shell fails,
                    // keep that shell alone rather than abandoning the cut. The bound is absolute
                    // while the merged I/sigma it tests saturates at the merge's own ISa (times the
                    // square root of the multiplicity), so a merge whose ISa has collapsed towards 1
                    // can fail it in every shell - and that is exactly the merge the search must not
                    // be handed whole, since the noise which drove ISa down is what the cut exists to
                    // remove. Abandoning it feeds back: more noise into the search, a weaker operator
                    // statistic, and a lost symmetry.
                    if (b > 0)
                        d_min_search = rs[lo].first;
                    else if (per >= 400)
                        d_min_search = rs[per - 1].first;
                    break;
                }
            }
        }
        return d_min_search;
    }

    // How precisely the measured beam centre has to be placed before the post-refinement takes it as a
    // second place the centre is believed to be (the bound on its beam move). The ceiling is the larger
    // of this and what the geometry asks of the centre (BeamCenterNeed_pxl).
    constexpr float MAX_BEAM_CENTER_SIGMA_PXL = 1.0f;


    // The twin-immune zone of the operators `higher` adds over `lower`, read on a P1 merge, as a
    // verdict: +1 the added operators are real (the zone is centric with margin), -1 they are a twin
    // law or a pseudo-symmetry (acentric with margin), 0 undecided - fewer than two orders apart
    // (the immunity argument holds for one coset), no zone reflections, or within the margin.
    //
    // The margin is the screw-axis convention (SearchSpaceGroupOptions::min_screw_absence_evidence):
    // the same log-likelihood-ratio units, and the same bound of 20 nats. Read over three batteries
    // the zones of genuine promotions sit at +60 nats and above and the zones behind the known
    // twins at -290 nats and below, with genuine trigonal crystals at -46 and -206 nats whose
    // promotion no gate refused - twinned by a law other than the 2-folds, which reaches their zone.
    // Read at the twin fraction those other laws show (twin_fraction_outside) the -206 one reads
    // +209, and the search itself now asks the zone of a promotion on a merge that reads twinned
    // (SearchSpaceGroup's twin-immune zone test); here it is read where a gate refused.
    //
    // Read on the CALIBRATED evidence: the zone's less what the acentric control shows the
    // normalisation to add per reflection (TwinImmuneZoneResult::control_excess_per_reflection). The
    // raw evidence rescued two refused 622 promotions - a 6/m crystal and a 312 one, H 4.7x and 5.2x
    // the parent's, R_meas 0.09 -> 0.34 under the higher group - whose zones read centric only
    // because everything did: a 67 A^2 anisotropy and a pseudo-translation had the control at
    // +0.10 nats per reflection, the zone at the same, and +124 nats over 947 reflections was the
    // normalisation's. Calibrated they read -115 and -86; the genuine promotions measured keep +140
    // and above.
    int TwinZoneVerdict(const std::vector<MergedReflection> &p1_merged, const gemmi::UnitCell &cell,
                        const SearchSpaceGroupResult &higher, const SearchSpaceGroupResult &lower,
                        ProcessResult &result, const std::vector<std::array<double, 3>> *tncs_vector = nullptr) {
        constexpr double DECISIVE_NATS = 20.0;
        if (!higher.point_group_representative || !lower.point_group_representative)
            return 0;
        if (higher.point_group_order != 2 * lower.point_group_order)
            return 0;
        const auto z = AnalyzeTwinImmuneZone(p1_merged, cell, *higher.point_group_representative,
                                             *lower.point_group_representative, tncs_vector, 1,
                                             higher.twin_fraction_outside);
        Logger logger("Rugnux");
        if (z.zones.empty() || z.zones[0].n == 0) {
            logger.Info("Twin-immune zone {} over {}: no zone reflections in the shells with signal "
                        "({} merged reflections read) - undecided", higher.point_group_hm,
                        lower.point_group_hm, p1_merged.size());
            return 0;
        }
        const auto &zone = z.zones[0];
        // Where the control reads more compressed than any twin can make it (zones_ambiguous), something
        // else - the overlapping spots of a long axis - compresses the zone as well, and a genuine zone
        // reads acentric: no verdict either way, as SearchSpaceGroup's own zone gate reads it. A 622
        // crystal with a very long axis, 95% of its spots overlapping and its control at 0.513, read its
        // genuine 2-folds at -319 nats and had the refusal of 622 stand on it.
        const int verdict = z.zones_ambiguous ? 0
                            : zone.calibrated_evidence_nats <= -DECISIVE_NATS ? -1
                            : zone.calibrated_evidence_nats >= DECISIVE_NATS ? +1 : 0;
        const std::string text = fmt::format(
                "{} over {}: operators {}; n {} <|E^2-1|> {:.3f} +- {:.3f} (control {:.3f}, {:+.3f} nats per "
                "reflection above acentric), centric read twinned at {:.2f}, evidence {:+.1f} nats, calibrated "
                "{:+.1f} ({:.2f}-{:.2f} A{}) -> {}",
                higher.point_group_hm, lower.point_group_hm, zone.operators, zone.n, zone.mean_abs_e2_minus_1,
                zone.standard_error, z.control.mean_abs_e2_minus_1, z.control_excess_per_reflection, z.twin_fraction,
                zone.evidence_nats, zone.calibrated_evidence_nats, z.d_max_A, z.d_min_A,
                z.tncs_normalised ? ", the pseudo-translation's modulation taken out" : "",
                z.zones_ambiguous
                ? "undecided - the control is compressed beyond a perfect twin, so genuine symmetry would read as the zone does"
                : verdict < 0 ? "acentric, the added operators are a twin law or a pseudo-symmetry"
                : verdict > 0 ? "centric, the added operators are real" : "undecided");
        // Recorded only where the zone DECIDED something. An undecided read decides nothing - the
        // rule stays as it was - and recording it had the report announce "a twin gate refused this
        // promotion, and the twin-immune zone decided it" over a line that says the opposite.
        if (verdict == 0) {
            logger.Info("Twin-immune zone {}", text);
            return 0;
        }
        result.twin_zone_decision = text;
        // The verdict as a VALUE, for the report to act on. Every caller acts on a decisive read -
        // the refusal stands or it is overturned - so recording it here records the decision, where
        // matching on the text records only the last comparison the run happened to make.
        result.twin_zone_refusal_stood = verdict < 0;
        return verdict;
    }

    // The rotations of a model's group on the data's axes: one set for each change of basis that
    // carries the model's cell onto the data's (CellMappingOperators). Empty where the two cells
    // describe different lattices.
    std::vector<std::vector<gemmi::Op::Rot>> ModelRotationsOnDataAxes(const gemmi::SpaceGroup &model_group,
                                                                      const gemmi::UnitCell &model_cell,
                                                                      const gemmi::UnitCell &data_cell) {
        std::vector<std::vector<gemmi::Op::Rot>> out;
        for (const gemmi::Op &op : CellMappingOperators(model_cell, data_cell)) {
            gemmi::GroupOps g = model_group.operations();
            g.change_basis_forward(op);
            const auto r = SortedRotations(g);
            if (std::find(out.begin(), out.end(), r) == out.end())
                out.push_back(r);
        }
        return out;
    }

    // The subgroup a twin-law merge is made in (<prefix>_twin_<SG>), and the law it carries, where the
    // adopted group may have absorbed a twin law. Candidates are the index-2 subgroups of `group`
    // (IndexTwoTwinSubgroups); where a decision of the search named one - the group a refused promotion
    // was adopted over, or the indexed lattice's group a metric re-ask promoted from - only that one,
    // and otherwise those the search confirmed as point-group finalists (the ledger's eligible rows).
    // Given the rotations of a model's group (`model`, ModelRotationsOnDataAxes), only a subgroup with
    // exactly those rotations instead: the merge the model's own symmetry asks for.
    // Among them, the one whose law agrees worst with the intensities (lowest Stage A CC): the
    // two-fold most likely to be the twin law. The rest are named for the report.

    std::optional<TwinSubgroupChoice> ChooseTwinSubgroup(const gemmi::SpaceGroup &group,
                                                         const SearchSpaceGroupResult &search,
                                                         const std::optional<gemmi::SpaceGroup> &named,
                                                         const std::vector<std::vector<gemmi::Op::Rot>> &model = {}) {
        const auto rotations = [](const gemmi::SpaceGroup &g) { return SortedRotations(g.operations()); };
        const auto law_cc = [&](const gemmi::Op &law) {
            const std::string t = law.as_hkl().triplet('h');
            for (const auto &s : search.operator_scores)
                if (s.op_triplet_hkl == t)
                    return s.cc;
            return std::numeric_limits<double>::infinity();
        };
        std::optional<TwinSubgroupChoice> best;
        double best_cc = 0.0;
        std::vector<std::string> names;
        for (const auto &t : IndexTwoTwinSubgroups(group)) {
            if (t.subgroup.operations().sym_ops.size() < 2)
                continue;                      // P1: a twin of it is not what a promotion absorbs
            const auto rots = rotations(t.subgroup);
            const bool qualifies = !model.empty()
                    ? std::find(model.begin(), model.end(), rots) != model.end()
                    : named
                    ? rotations(*named) == rots
                    : std::any_of(search.point_group_ledger.begin(), search.point_group_ledger.end(),
                                  [&](const PointGroupLedgerEntry &e) {
                                      return e.eligible && e.representative
                                             && rotations(*e.representative) == rots;
                                  });
            if (!qualifies)
                continue;
            names.push_back(t.subgroup.xhm());
            const gemmi::Op *law = &t.laws.front();
            for (const auto &l : t.laws)
                if (law_cc(l) < law_cc(*law))
                    law = &l;
            if (!best || law_cc(*law) < best_cc) {
                best = TwinSubgroupChoice{t.subgroup, *law, {}};
                best_cc = law_cc(*law);
            }
        }
        if (best)
            for (const auto &n : names)
                if (n != best->subgroup.xhm())
                    best->others.push_back(n);
        return best;
    }

    // The perfect-twin hypotheses beside the adopted group that a refused promotion leaves: each other
    // index-2 subgroup of the refused group (SiblingTwinSubgroups), with the law of its coset that agrees
    // worst with the intensities (lowest Stage A CC), as ChooseTwinSubgroup takes it. Given the rotations of
    // a model's group, only the sibling with exactly those. Empty where nothing was refused.
    std::vector<TwinSubgroupChoice> SiblingTwinChoices(const gemmi::SpaceGroup &adopted,
                                                       const SearchSpaceGroupResult &search,
                                                       const std::vector<std::vector<gemmi::Op::Rot>> &model = {}) {
        std::vector<TwinSubgroupChoice> out;
        if (!search.refused_point_group_representative)
            return out;
        const auto law_cc = [&](const gemmi::Op &law) {
            const std::string t = law.as_hkl().triplet('h');
            for (const auto &s : search.operator_scores)
                if (s.op_triplet_hkl == t)
                    return s.cc;
            return std::numeric_limits<double>::infinity();
        };
        for (const auto &t : SiblingTwinSubgroups(adopted, *search.refused_point_group_representative)) {
            if (!model.empty()
                && std::find(model.begin(), model.end(), SortedRotations(t.subgroup.operations())) == model.end())
                continue;
            const gemmi::Op *law = &t.laws.front();
            for (const auto &l : t.laws)
                if (law_cc(l) < law_cc(*law))
                    law = &l;
            out.push_back(TwinSubgroupChoice{t.subgroup, *law, {}, true});
        }
        return out;
    }


    // `group` carried into the setting a Miller-index reindex q (h' = q h) takes the merge to, with the
    // centring that setting describes - the move the metric re-ask makes with the lattice. Empty where
    // no setting in GEMMI's table names the result.
    std::optional<gemmi::SpaceGroup> GroupInReindexedSetting(const gemmi::SpaceGroup &group,
                                                             const gemmi::Mat33 &q, char centring) {
        try {
            gemmi::Op hkl = gemmi::Op::identity();
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j)
                    hkl.rot[i][j] = static_cast<int>(std::lround(q[j][i])) * gemmi::Op::DEN;  // apply_to_hkl uses rot^T
            gemmi::Op cob = hkl.inverse();
            for (int i = 0; i < 12; ++i)
                for (int j = 0; j < 12; ++j)
                    for (int k = 0; k < 12; ++k) {
                        cob.tran = {i * gemmi::Op::DEN / 12, j * gemmi::Op::DEN / 12, k * gemmi::Op::DEN / 12};
                        gemmi::GroupOps gops = group.operations();
                        gops.change_basis_forward(cob);
                        gops.cen_ops = gemmi::centring_vectors(centring);
                        if (const gemmi::SpaceGroup *found = gemmi::find_spacegroup_by_ops(gops))
                            return *found;
                    }
        } catch (const std::exception &) {
        }
        return std::nullopt;
    }
}

// The molecular replacement of a live run started on the geometry pre-pass's merge (Rugnux.h): the merge it
// searches - the pre-pass's P1 merge averaged into a group of its own search, on the axes the answer's files
// would be written on - and the search, its log held until the answer's merge reads it.
struct Rugnux::EarlyMolecularReplacement {
    std::vector<MergedReflection> merged;
    UnitCell cell;
    gemmi::SpaceGroup space_group;
    Logger log = Logger::Buffered();
    std::future<MolecularReplacementResult> run;
};

// A P1 merge averaged into the asymmetric unit of `sg`, each reflection weighted by 1/sigma^2; the
// reflections `sg` makes absent left out.
static std::vector<MergedReflection> AverageIntoGroup(const std::vector<MergedReflection> &p1,
                                                      const gemmi::SpaceGroup &sg, const UnitCell &cell) {
    const HKLKeyGenerator key_gen(/*merge_friedel=*/true, sg);
    std::map<std::array<int, 3>, std::pair<double, double>> sums;   // sum of w I, sum of w
    for (const MergedReflection &r : p1) {
        if (!std::isfinite(r.I) || !(r.sigma > 0.0f) || key_gen.IsSystematicallyAbsent(r.h, r.k, r.l))
            continue;
        const HKLKey key = key_gen(r.h, r.k, r.l);
        const double w = 1.0 / (static_cast<double>(r.sigma) * r.sigma);
        auto &[wi, ws] = sums[{key.h, key.k, key.l}];
        wi += w * r.I;
        ws += w;
    }
    const gemmi::UnitCell uc(cell);
    std::vector<MergedReflection> out;
    for (const auto &[hkl, sum] : sums) {
        MergedReflection m;
        m.h = hkl[0];
        m.k = hkl[1];
        m.l = hkl[2];
        m.I = static_cast<float>(sum.first / sum.second);
        m.sigma = static_cast<float>(1.0 / std::sqrt(sum.second));
        m.d = static_cast<float>(uc.calculate_d({{m.h, m.k, m.l}}));
        out.push_back(m);
    }
    return out;
}

// Proper rotations of a crystal system's holohedry - what a lattice of that class carries, and the
// bound SearchSpaceGroup caps its point-group candidates at.
static size_t HolohedryRotations(gemmi::CrystalSystem system) {
    switch (system) {
        case gemmi::CrystalSystem::Triclinic:    return 1;
        case gemmi::CrystalSystem::Monoclinic:   return 2;
        case gemmi::CrystalSystem::Orthorhombic: return 4;
        case gemmi::CrystalSystem::Trigonal:     return 6;
        case gemmi::CrystalSystem::Tetragonal:   return 8;
        case gemmi::CrystalSystem::Hexagonal:    return 12;
        case gemmi::CrystalSystem::Cubic:        return 24;
    }
    return 1;
}

// The lattice METRIC can carry more rotational symmetry than the group the intensities supported.
// That is not by itself a mistake - a pseudo-symmetric metric is ordinary, and only the intensities
// can say whether the extra rotations are real - but it is where the corpus's symmetry under-calls
// live, so the run says it out loud rather than leaving the user to notice. It decides nothing: no
// threshold, no promotion, no demotion.
//
// The metric symmetry is Le Page's, and its obliquity is the continuous measure of how nearly a
// two-fold holds; 1 degree is the middle of the band over which the answer is stable.
// Following Le Page (1982) J. Appl. Cryst. 15, 255-259
static void WarnIfMetricHostsMoreSymmetry(const std::optional<UnitCell> &cell,
                                          const gemmi::SpaceGroup &sg) {
    if (!cell)
        return;
    Logger logger("Rugnux");
    const gemmi::UnitCell gc(cell->a, cell->b, cell->c, cell->alpha, cell->beta, cell->gamma);
    const size_t metric_rotations =
        gemmi::find_lattice_symmetry(gc, sg.centring_type(), LATTICE_MAX_OBLIQUITY_DEG).sym_ops.size();
    const size_t group_rotations = sg.operations().sym_ops.size();
    if (metric_rotations <= group_rotations)
        return;
    // The proper rotations of each holohedry, which is what find_lattice_symmetry returns.
    const char *metric_system = "a higher";
    switch (metric_rotations) {
        case 2:  metric_system = "monoclinic";   break;
        case 4:  metric_system = "orthorhombic"; break;
        case 6:  metric_system = "trigonal";     break;
        case 8:  metric_system = "tetragonal";   break;
        case 12: metric_system = "hexagonal";    break;
        case 24: metric_system = "cubic";        break;
        default: break;
    }
    logger.Warning("The cell metric is {} - it admits {} rotations where {} has {}. Whether the extra "
                   "ones were tested against the intensities depends on the lattice class the search "
                   "was given: where that class is lower than the metric, they were never enumerated, "
                   "so their absence here is not evidence against them. This is a note, not a "
                   "correction. Where the higher symmetry is real, merging in it would raise "
                   "multiplicity and completeness.",
                   metric_system, metric_rotations, sg.xhm(), group_rotations);
}

OtherCellForm LeaveOutOtherCellForms(std::vector<IntegrationOutcome> &outcomes, const UnitCell &given_cell, Logger &logger) {
    const double given = CrystalLattice(given_cell).CalcVolume();
    std::vector<double> rel;
    std::vector<UnitCell> cells;
    for (const auto &o : outcomes)
        if (!o.stills.empty()) {
            rel.push_back(o.latt.CalcVolume() / given - 1.0);
            cells.push_back(o.latt.GetUnitCell());
        }
    auto [low, high] = GivenCellPopulation(cells, given_cell);
    std::string all;
    for (double r : rel)
        all += fmt::format(" {:.4f}", r);
    logger.Debug("Given cell: refined volumes relative to it:{}", all);
    // A histogram valley alone does not make two crystal forms: one form whose cell drifts - a crystal
    // swelling with dose, a cell refined a little differently in different orientations - falls into
    // groups too (a drift through its range piles up at its two ends), and leaving one group out throws
    // away part of the data of one structure. Measured: a rotation sweep processed as stills, its cell
    // 0.25 % larger in volume in the second half than in the first, lost 841 of 1800 frames to the
    // valley. Two forms of one protein that index on one cell differ by far more (9 % between the two
    // forms of the battery's two-form sample), so groups closer than MIN_FORM_SEPARATION are one form.
    // Their intensities would be the better judge, but a stills merge of groups taken from different
    // orientations of one rotating crystal correlates only 0.8 with itself (0.66-0.88 measured), which
    // is no clearer a line than the cells draw.
    if (std::isfinite(low) || std::isfinite(high)) {
        double sum_in = 0.0, sum_out = 0.0;
        size_t n_in = 0, n_out = 0;
        for (double r : rel)
            (r >= low && r <= high) ? (sum_in += r, ++n_in) : (sum_out += r, ++n_out);
        const double separation = std::fabs(sum_out / n_out - sum_in / n_in);
        if (separation < MIN_FORM_SEPARATION) {
            logger.Info("Given cell: the frames outside its volume population ({:+.2f}% to {:+.2f}%) are "
                        "{:.2f}% from it in volume, too close to be another crystal form - every frame is merged",
                        100 * low, 100 * high, 100 * separation);
            low = -std::numeric_limits<double>::infinity();
            high = std::numeric_limits<double>::infinity();
        }
    }
    // The other form, for the report: the largest population left out - not every frame left out, which
    // can include a few frames indexed on a multiple of the cell. Told by its mean, not its bounds: the bounds
    // kept come from GivenCellPopulation, which bins volumes computed its own way, so the valley a population
    // shares with them can fall a rounding inside the kept range and the other form would go unreported.
    std::optional<CellPopulationRange> other;
    for (const auto &q : CellPopulations(rel))
        if ((q.mean < low || q.mean > high) && (!other || q.count > other->count))
            other = q;
    size_t below = 0, above = 0;
    std::vector<UnitCell> other_cells;
    for (auto &o : outcomes) {
        if (o.stills.empty())
            continue;
        const double r = o.latt.CalcVolume() / given - 1.0;
        if (r < low || r > high) {
            o.stills.clear();
            (r < low ? below : above)++;
            if (other && r >= other->low && r <= other->high)
                other_cells.push_back(AlignedCell(o.latt.GetUnitCell(), given_cell));
        }
    }
    if (below + above > 0)
        logger.Info("Given cell: {} of {} indexed frames refined to a cell outside its population "
                    "({:+.1f}% to {:+.1f}% in volume) and are left out of the merge - {} smaller, {} larger",
                    below + above, rel.size(), 100 * low, 100 * high, below, above);
    return {other_cells.size(), rel.size(), MeanUnitCell(other_cells), below + above};
}

void LogCellMetric(Logger &logger, const CellMetric &metric, const std::vector<gemmi::Op> &ops,
                   const std::vector<double> &metric_log_odds) {
    const auto sd = [&](int j, double unit) { return metric.variance[j] > 0 ? std::sqrt(metric.variance[j]) * unit : NAN; };
    logger.Info("Indexing ambiguity: the crystals' own cells scatter by {:.2f}/{:.2f}/{:.2f}% in shape and "
                "{:.2f}/{:.2f}/{:.2f} deg in angle ({} crystals; {} cell(s) shared exactly by several crystals "
                "are the prior and say nothing)", sd(0, 100.0), sd(1, 100.0), sd(2, 100.0),
                sd(3, 180.0 / std::numbers::pi), sd(4, 180.0 / std::numbers::pi), sd(5, 180.0 / std::numbers::pi),
                metric.crystals, metric.priors.size());
    for (size_t i = 0; i < ops.size() && i < metric_log_odds.size(); ++i)
        logger.Info("Indexing ambiguity {}: a crystal's own cell favours as indexed by a median log-likelihood "
                    "of {:.2f}", IndexTriplet(ops[i]), metric_log_odds[i]);
}

OtherCellForm LeaveOutMinorCellForm(std::vector<IntegrationOutcome> &outcomes, const UnitCell &cell,
                                    const IndexingSettings &settings, Logger &logger) {
    std::vector<size_t> frame;
    std::vector<UnitCell> cells;
    for (size_t i = 0; i < outcomes.size(); i++)
        if (!outcomes[i].stills.empty()
            && outcomes[i].latt.GetUnitCell().is_close(cell, settings.GetUnitCellDistTolerance(),
                                                       settings.GetUnitCellAngleTolerance_deg())) {
            frame.push_back(i);
            cells.push_back(outcomes[i].latt.GetUnitCell());
        }
    const CellForms forms = SeparateCellForms(cells, cell);
    std::string all;
    for (double x : forms.coordinate)
        all += fmt::format(" {:.4f}", x);
    logger.Debug("Crystal forms: the frames' cell shapes along their largest spread:{}", all);
    if (forms.minor_frames == 0) {
        logger.Info("Crystal forms: the {} frames on the run's cell are one form", cells.size());
        return {0, cells.size(), std::nullopt, 0};
    }
    for (size_t k = 0; k < frame.size(); k++)
        if (forms.form[k] == 1)
            outcomes[frame[k]].stills.clear();
    const UnitCell &m = *forms.minor_cell;
    logger.Warning("Crystal forms: {} of the {} frames on the run's cell ({:.0f}%) are another crystal form, "
                   "cell {:.2f} {:.2f} {:.2f} {:.2f} {:.2f} {:.2f} ({:.1f}% apart in shape), and are left out of "
                   "the merge, which is of the major form. To process the other form, run with -C "
                   "\"{:.2f},{:.2f},{:.2f},{:.2f},{:.2f},{:.2f}\"",
                   forms.minor_frames, cells.size(), 100.0 * forms.minor_frames / cells.size(),
                   m.a, m.b, m.c, m.alpha, m.beta, m.gamma, 100.0 * forms.separation,
                   m.a, m.b, m.c, m.alpha, m.beta, m.gamma);
    return {forms.minor_frames, cells.size(), forms.minor_cell, forms.minor_frames};
}

// The observations AcceptReflection refuses for a background variance below zero (see there), counted so the
// log says how many there were and on how many frames: a module that stopped counting on a frame gives dozens.
static void LogNegativeVariance(const std::vector<IntegrationOutcome> &outcomes, int nthreads, Logger &logger) {
    std::vector<size_t> negative(outcomes.size(), 0);   // per frame
    ParallelChunks(static_cast<int>(outcomes.size()), nthreads, [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i)
            for (const auto &r : outcomes[i].stills)
                negative[i] += r.var_bkg < 0.0f;
    });
    size_t observations = 0, frames = 0;
    for (const size_t n : negative) {
        observations += n;
        frames += n > 0;
    }
    if (observations > 0)
        logger.Info("Scaling: {} observations on {} frames are left out - their background variance is below zero, "
                    "which pixels counting photons cannot give", observations, frames);
}

StillsMergeResult StillsScaleMerge(const DiffractionExperiment &experiment, std::vector<IntegrationOutcome> &outcomes,
                                   const std::optional<UnitCell> &reference_cell,
                                   const std::optional<StillsRunWidth> &run_width,
                                   const std::vector<MergedReflection> &reference_data, bool for_search,
                                   bool verdicts, int nthreads, Logger &logger,
                                   const std::function<void(const std::string &)> &phase,
                                   const ObservationSpill &spill) {
    // Self-scale each image against the running merge with ScaleOnTheFly (fixed partiality), then merge
    // directly. This runs even with an external reference: the reference is used only to break the
    // per-image indexing ambiguity and to report CCref / inherit the R-free set, NOT as a scale anchor
    // (scaling each image against a foreign dataset injects cross-dataset systematics and is a worse
    // reference than the data's own merge). One pass: the per-image scale G is the exact one-pass
    // solution, so iterating would only rebuild the reference from the freshly-scaled (noisy) data and
    // degrade weak stills (measured CC1/2 collapse at the default 3 iters).
    StillsMergeResult out;
    // A search merge only looks: the frames leave it with the scales they came with, so the merge that is
    // written starts from the frames as they were integrated - in --mode mx as in --mode scale, which reads
    // them so from the _process.h5.
    struct FrameScale { std::optional<float> cc, g; std::optional<int64_t> cc_n; };
    std::vector<FrameScale> before;
    ObservationArray<float> before_corr;   // every frame's observations' image_scale_corr, frame after frame
    if (for_search) {
        size_t n = 0;
        for (const auto &o : outcomes)
            n += o.stills.size();
        before_corr = ObservationArray<float>(n, spill);
        size_t j = 0;
        for (const auto &o : outcomes) {
            before.push_back(FrameScale{o.image_scale_cc, o.image_scale_g, o.image_scale_cc_n});
            for (const auto &r : o.stills)
                before_corr[j++] = r.image_scale_corr;
        }
    }
    if (!for_search)
        LogNegativeVariance(outcomes, nthreads, logger);
    // The run's observations sorted by reflection, the view every merge below reads (StillsObservationStore);
    // refreshed from the frames wherever their partialities or scales have changed.
    std::optional<StillsObservationStore> store;
    {
        TimingMark store_mark(logger, "stills observation store");
        store.emplace(MergeOnTheFly(experiment).ReferenceCell(reference_cell), outcomes, nthreads, spill);
    }
    {
        phase("Scaling images");
        TimingMark scale_mark(logger, "stills scaling images");
        ScaleOnTheFly(experiment, MergeAll(experiment, *store, outcomes, nthreads, reference_cell), *store).Scale(outcomes, nthreads);
    }
    // Physical partiality post-refinement (default on; --simple-stills disables): refine a per-crystal
    // orientation tilt against the running merge and recompute each reflection's partiality + scale
    // correction (no re-integration). Never for the P1 search pass.
    if (!for_search && experiment.GetScalingSettings().GetStillsPartialityRefine()) {
        phase("Partiality post-refine");
        TimingMark refine_mark(logger, "stills partiality post-refine");
        StillsPartialityRefine refiner(experiment);
        const double mean_tilt = refiner.Run(outcomes, nthreads, reference_cell, run_width, &out.used_width,
                                             &out.used_prior, &*store);
        logger.Info("Stills partiality post-refine: mean |dpsi| = {:.3f} deg", mean_tilt);
        // The refine fits its OWN per-image scale, with no floor, and adopts it unconditionally
        // when the image has no prior CC - which is exactly the state the guard above leaves. So
        // the guard was protecting nothing: measured on a jet dataset, of 367 images it left
        // unscaled only 8 were still unscaled in the output, and 53 reached the merge at or below
        // a fiftieth of the run median, the worst at a 4525th. Whatever produced the final scale,
        // it is the final scale that has to be credible.
        ScaleOnTheFly::RejectCollapsedScales(outcomes);
    }

    store->Refresh(outcomes, nthreads);
    StillsMergeScaled(experiment, outcomes, reference_cell, reference_data, for_search, verdicts, nthreads, logger,
                      phase, out, std::nullopt, std::nullopt, &*store);

    for (size_t i = 0, j = 0; i < before.size(); ++i) {
        outcomes[i].image_scale_cc = before[i].cc;
        outcomes[i].image_scale_g = before[i].g;
        outcomes[i].image_scale_cc_n = before[i].cc_n;
        for (auto &r : outcomes[i].stills)
            r.image_scale_corr = before_corr[j++];
    }
    return out;
}

void StillsMergeScaled(const DiffractionExperiment &experiment, const std::vector<IntegrationOutcome> &outcomes,
                       const std::optional<UnitCell> &reference_cell,
                       const std::vector<MergedReflection> &reference_data, bool for_search, bool verdicts,
                       int nthreads, Logger &logger, const std::function<void(const std::string &)> &phase,
                       StillsMergeResult &out, const std::optional<std::array<double, 3>> &error_model_start,
                       std::optional<int32_t> group, const StillsObservationStore *store) {
    phase("Merging");
    TimingMark merge_mark(logger, "stills error model and merge");
    MergeOnTheFly merge_engine(experiment);
    merge_engine.Threads(nthreads);
    // For the de-novo P1 pass (for_search) drop the ice-ring reflections from the merged
    // intensities and the error model, so the space-group search sees clean data; the final
    // in-symmetry merge keeps them so completeness is not lost.
    merge_engine.ExcludeIceRings(for_search);
    if (reference_cell)
        merge_engine.ReferenceCell(*reference_cell);
    // Merge-consistency filter: on floods with many spurious lattices (e.g. XFEL large cells)
    // most indexed crystals do not correlate with the true structure; --min-image-cc drops the
    // crystals whose per-image CC to the reference is below the limit, so the merge keeps only
    // the coherent (real) ones. Set before the error model so the model, the merge and the
    // reported statistics are all fitted over the same set of images. The P1 search pass keeps
    // every image: its job is to find the symmetry, not to produce final intensities.
    merge_engine.FilterByImageCC(!for_search && experiment.GetScalingSettings().GetMinCCForImage() > 0.0);
    if (group) {
        merge_engine.OnlyGroup(*group);
        if (error_model_start)
            merge_engine.FixedErrorModel((*error_model_start)[0], (*error_model_start)[1], (*error_model_start)[2]);
    } else if (error_model_start)
        merge_engine.ErrorModelStart((*error_model_start)[0], (*error_model_start)[1], (*error_model_start)[2]);
    {
        TimingMark error_model_mark(logger, "stills error model");
        if (store)
            merge_engine.RefineErrorModel(*store, outcomes);
        else
            merge_engine.RefineErrorModel(outcomes);
    }
    if (merge_engine.ErrorModelActive()) {
        out.error_model = {merge_engine.ErrorModelA(), merge_engine.ErrorModelB(), merge_engine.ErrorModelC()};
        // XDS convention, sigma^2 = a*(sigma0^2 + b*I^2 + c*((1-p)/p)^2*I^2). No ISa: on stills 1/b is
        // the ceiling of one still observation, not what CORRECT.LP's ISa measures.
        const auto em = ToXdsErrorModel(merge_engine.ErrorModelA(), merge_engine.ErrorModelB());
        logger.Info("Error model (XDS convention): a={:.3f} b={:.3e} c={:.3e} chi2={:.2f}",
                    em.a, em.b, ToXdsPartialityTerm(merge_engine.ErrorModelA(), merge_engine.ErrorModelC()),
                    merge_engine.ErrorModelChi2());
    }
    std::vector<MergedReflection> merged;
    {
        TimingMark add_mark(logger, "stills merge, observations added");
        if (store)
            merged = merge_engine.MergeStore(*store, outcomes, 1);
        else
            merge_engine.AddImages(outcomes);
    }
    if (!for_search)
        logger.Info("Merge: {} merged observations have a partiality below {}", merge_engine.FarTailCount(),
                    MergeOnTheFly::FAR_TAIL_PARTIALITY);
    if (verdicts)
        out.verdicts = merge_engine.Verdicts(outcomes, store ? store->Spill() : ObservationSpill{});
    out.merged = store ? merge_engine.ExportReflections(std::move(merged)) : merge_engine.ExportReflections();
    merge_mark.Stop();

    // Automatic high-resolution cutoff (post-merge): trim the written reflections + reported
    // shells to the CC1/2 fall-off. The merge, scaling and error model above ran over the full
    // range, and the _process.h5 is written from the per-image outcomes, so no data is lost. A
    // manual --scaling-high-resolution wins; the P1 search merge (for_search) is never cut so the
    // space-group search still sees the full range.
    const auto &cut_ss = experiment.GetScalingSettings();
    out.d_min = ApplyResolutionCutoff(out.merged, cut_ss.GetHighResolutionLimit_A(), cut_ss.GetResolutionCutoff(),
                                      cut_ss.GetResolutionCCTarget(), for_search, logger, &out.resolution_fit_A);

    phase("Computing statistics");
    TimingMark stats_mark(logger, "stills statistics");
    out.statistics = merge_engine.MergeStats(out.merged, outcomes, reference_data, out.d_min, std::nullopt, store);
    out.statistics.image_merged = merge_engine.ImagesMerged();
    // The same kept reflections binned over the reference range (--report-resolution); the
    // stills error model is fitted over the whole range already, so no ISa of its own.
    if (const auto range = cut_ss.GetReportResolutionRange_A(); range && !for_search)
        out.reference_statistics = merge_engine.MergeStats(out.merged, outcomes, reference_data, std::nullopt, range, store);
    // No asymptote tier, and the stills ISa already IS the whole-range 1/b.
    const auto em = ToXdsErrorModel(merge_engine.ErrorModelA(), merge_engine.ErrorModelB());
    out.isa = em.isa;
    out.isa_resolved = merge_engine.ErrorModelBResolved();
    out.a = em.a;
    out.b = em.b;
    out.c = ToXdsPartialityTerm(merge_engine.ErrorModelA(), merge_engine.ErrorModelC());
}

std::vector<MergedOutput> MergeStillsGroups(const DiffractionExperiment &experiment,
                                            std::vector<IntegrationOutcome> &outcomes,
                                            const std::vector<int32_t> &image_group,
                                            const std::vector<std::string> &group_names,
                                            const std::optional<std::array<double, 3>> &error_model,
                                            const std::vector<MergedReflection> &all,
                                            const UnitCell &cell, const gemmi::SpaceGroup *twin_sg,
                                            const std::vector<MergedReflection> &reference_data,
                                            const OutputProvenance &provenance, const ErrorModelReport &em_report,
                                            const TwinningAnalysisResult &twinning, int nthreads, Logger &logger,
                                            const ObservationSpill &spill) {
    for (size_t i = 0; i < outcomes.size(); i++)
        outcomes[i].group = i < image_group.size() ? image_group[i] : -1;
    // One view of the observations for all the groups, each merge taking its own frames from it.
    const StillsObservationStore store(MergeOnTheFly(experiment).ReferenceCell(cell), outcomes, nthreads, spill);
    FrenchWilsonOptions fw_opts;
    fw_opts.num_threads = nthreads;
    fw_opts.anisotropy_hkl = AnisotropyPriorHKL(all, gemmi::UnitCell(cell), twin_sg);

    std::vector<MergedOutput> out;
    for (size_t g = 0; g < group_names.size(); g++) {
        StillsMergeResult r;
        // Each group is cut where its own CC1/2 falls off: a weaker group written to the cut of the merge of all
        // carries shells of noise into a difference map with a stronger one.
        try {
            StillsMergeScaled(experiment, outcomes, cell, reference_data, /*for_search=*/false, /*verdicts=*/false,
                              nthreads, logger, [](const std::string &) {}, r, error_model, static_cast<int32_t>(g),
                              &store);
        } catch (const JFJochException &e) {
            // A group with no or too few merged frames has no statistics; the other groups are still written.
            logger.Warning("Group {} is not written: {}", group_names[g], e.what());
            continue;
        }
        ApplyFrenchWilson(r.merged, experiment.GetSpaceGroupOrP1(), fw_opts);
        // The free set of the merge of all frames, which the model was validated and refined with: every group's
        // refinement then keeps the same reflections out.
        ApplyReferenceFreeFlags(r.merged, experiment.GetSpaceGroupOrP1(), all);
        const auto &o = r.statistics.overall;
        logger.Info("Group {}: {} frames merged, {} unique reflections to {}, completeness {:.1f}%, CC1/2 {:.1f}%",
                    group_names[g], std::count(r.statistics.image_merged.begin(), r.statistics.image_merged.end(), 1),
                    o.unique_reflections, r.d_min ? fmt::format("{:.2f} A", *r.d_min) : std::string("the edge"),
                    o.possible_unique_reflections > 0 ? 100.0 * o.unique_reflections / o.possible_unique_reflections
                                                      : 0.0,
                    100.0 * o.cc_half);
        out.push_back(MergedOutput{"_" + group_names[g], MergedMtzTable(r.merged, cell, experiment, provenance),
                                   r.merged, cell, experiment, r.statistics, em_report, twinning, {}});
        // The group's own cell, the median of its merged frames' (written with the cell of all frames, as every group)
        std::array<std::vector<float>, 6> p;
        for (size_t i = 0; i < outcomes.size() && i < r.statistics.image_merged.size(); i++)
            if (outcomes[i].group == static_cast<int32_t>(g) && r.statistics.image_merged[i] == 1) {
                const UnitCell c = outcomes[i].latt.GetUnitCell();
                const float v[6] = {c.a, c.b, c.c, c.alpha, c.beta, c.gamma};
                for (int k = 0; k < 6; k++)
                    p[k].push_back(v[k]);
            }
        if (!p[0].empty()) {
            for (auto &v: p)
                std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
            const size_t m = p[0].size() / 2;
            out.back().frames_cell = UnitCell{p[0][m], p[1][m], p[2][m], p[3][m], p[4][m], p[5][m]};
            logger.Info("Group {}: cell {:.3f} {:.3f} {:.3f} {:.2f} {:.2f} {:.2f}, the median of its {} merged frames",
                        group_names[g], p[0][m], p[1][m], p[2][m], p[3][m], p[4][m], p[5][m], p[0].size());
        }
    }
    for (auto &o: outcomes)
        o.group = -1;
    return out;
}

bool Rugnux::ScaleMergeAndSymmetry(PipelineLocals &p) {
    auto &logger = p.logger;
    auto &result = p.result;
    auto &observer = p.observer;
    auto &geometry_prepass = p.geometry_prepass;
    auto &full = p.full;
    auto &images_to_process = p.images_to_process;
    auto &prepass_images = p.prepass_images;
    auto &write_output = p.write_output;
    auto &plots = p.plots;
    auto *const writer = p.sink;   // a _process.h5 open: that file is written whole by every pass that opens it
    auto &indexer = p.indexer;
    auto &ambiguity_reference = p.ambiguity_reference;
    auto &superseded = p.superseded;
    auto &census_future = p.census_future;
    auto &start_time = p.start_time;
    auto &end_msg = p.end_msg;
    auto &unmerged_mtz = p.unmerged_mtz;
    // Scaling/merging is a long post-pass; report each sub-step as a phase so the GUI progress
    // bar reflects what is happening instead of freezing on one label.
    auto phase = [&](const std::string &p) {
        if (observer) observer->OnPhase(p);
    };
    phase("Scaling and merging");
    Step(geometry_prepass ? "Scaling and post-refinement" : "Scaling and merging");
    // The pass in the doubled cell, beside the half cell's: its space-group search is bounded by the half
    // cell's group (DoubledCellSearchBounds), so it waits for that search to decide.
    if (doubled_cell_pass_ && doubled_beside_) {
        TimingMark mark(logger, "half cell's group wait");
        DoubledCellSearchBounds(doubled_beside_->probe, doubled_beside_->WaitHalfGroup());
    }
    // Whether the reflections the engine ingested are still indexed as they were (the final merge made
    // ahead, below): every change of basis of the integrated reflections clears it.
    bool spec_same_ingest = true;

    // Ice-ring handling (--detect-ice-rings): flag reflections sitting on a hexagonal-ice powder
    // ring. Their integrated intensity is contaminated by the strong, variable ice background, so
    // they drag the per-image scale fit. Flag them here so scaling (the per-image G fit and the
    // fulls refit) skips them. The stills merge keeps them; the rotation merge decides ring by ring
    // whether to merge, down-weight or reject them (DecideIceRings) - dropping them all would gut
    // low/mid-resolution completeness on crystals whose rings do them no harm.
    // The eleven hexagonal-ice bands cover 16-26% of the unique reflections at typical resolutions
    // whether or not the crystal has any ice, so handling ice unconditionally taxes clean data for
    // nothing. Gate the flagging on the run's own measured ice strength (1 = no ice; the strongest
    // ring over the smooth radial background, measured on the peak-excluded profile so Bragg peaks
    // cannot pose as ice). The score is logged either way, so a run that gates off still reports why.
    // Ice is looked for on TWO channels, because it arrives in two forms. Fine-grained ice is a
    // smooth powder ring and shows up in the radial profile (ice_ring_score). Ice in large
    // crystallites arrives as discrete reflections instead, leaves the profile flat, and is only
    // visible as a pile-up of found SPOTS on the ring positions - measured against the same q width
    // of ice-free flanks beside them, so the fall-off of spot density with resolution cancels. On
    // the rotation battery the two channels barely overlap: the crystals with smooth ice read
    // 2.1-2.4 / ~1.0, the ones whose spots are mostly ice read ~1.1 / 3.8-14.6, and a clean crystal
    // reads 1.04 on both. Either channel alone is blind to half the cases. A channel that was not
    // measured is no evidence of ice.
    // A joint merge of sweeps has no images to measure ice on: it pools what its sweeps' own runs measured
    // on theirs - the frames' scores and the spots on the bands and in their flanks - and decides once, for
    // the crystal, as one run of all their frames would have. One crystal carries one ice, and a sweep's
    // own ratio, read on fewer frames, scatters about the gate where the crystal's sits near it.
    const float ice_min_score = experiment_.GetScalingSettings().GetIceMinScore();
    const float ice_min_spot_ratio = experiment_.GetScalingSettings().GetIceMinSpotRatio();
    std::optional<float> ice_score = plots.GetIceRingScore();
    std::optional<float> ice_spot_ratio = plots.GetIceRingSpotRatio();
    plots.GetIceRingSums(result.ice_sums.ring_spots, result.ice_sums.control_spots, result.ice_sums.score_sum,
                         result.ice_sums.score_frames);
    if (!integrated_ice_.empty()) {
        ice_score = PooledIceScore(integrated_ice_);
        ice_spot_ratio = PooledIceSpotRatio(integrated_ice_);
    }
    const bool ice_present = (ice_score && *ice_score >= ice_min_score)
                          || (ice_min_spot_ratio > 0.0f && ice_spot_ratio && *ice_spot_ratio >= ice_min_spot_ratio);
    result.ice_ring_score = ice_score;
    result.ice_spot_ratio = ice_spot_ratio;
    result.ice_sums.found = ice_present;
    const bool flag_ice = experiment_.IsDetectIceRings() && ice_present;
    const float ice_width = config_.spot_finding.ice_ring_width_Q_recipA;

    // Overloads, for the report: the integrated reflections a saturated signal pixel made unmeasurable.
    // Counted before anything below drops or flags one. The merge leaves them out (a rotation merge
    // drops the whole rocking event) - they are the strongest reflections, mostly at low resolution,
    // and what a model's low-resolution terms rest on. The ice flags are set in the same sweep. Integer
    // counts, one image per task: the totals do not depend on the split.
    TimingMark ends_mark(logger, "sweep ends, overloads, ice rings");
    // One walk over the reflections, per frame, for all three: what the sweep ends are decided on, the
    // overload counts and the ice flags. The counts are added up below over the frames still in.
    auto &outcomes = indexer->GetIntegrationOutcome();
    struct FrameCounts { int64_t all = 0, low = 0, over = 0, over_low = 0, on_ice = 0; };
    std::vector<SweepEndTally> tally(outcomes.size());
    std::vector<FrameCounts> counts(outcomes.size());
    ParallelFor(static_cast<int>(outcomes.size()), config_.nthreads, [&](int o) {
        tally[o] = TallySweepEnd(outcomes[o]);
        FrameCounts &c = counts[o];
        outcomes[o].ForEachReflection([&](auto &r) {
            const bool low_res = r.d >= OVERLOAD_LOW_RES_A;
            ++c.all;
            c.low += low_res;
            if (r.overloaded) {
                ++c.over;
                c.over_low += low_res;
            }
            if (flag_ice) {
                r.on_ice_ring = IsOnIceRing(r.d, ice_width);
                c.on_ice += r.on_ice_ring;
            }
        });
    });
    if (experiment_.IsRotationIndexing()) {
        const auto [at_start, at_end] = TrimBlankSweepEnds(outcomes, tally);
        result.blank_start_frames = at_start;
        result.blank_end_frames = at_end;
        if (at_start + at_end > 0)
            logger.Info("Sweep ends: left out {} frame(s) at the start and {} at the end that recorded no "
                        "diffraction - a shutter or beam that was not on them", at_start, at_end);
    }
    // Stills given a cell: only the frames of its population are merged.
    if (!experiment_.IsRotationIndexing() && stills_user_cell_) {
        end_msg.stills_given_cell = stills_user_cell_;
        result.other_cell_form = LeaveOutOtherCellForms(outcomes, *stills_user_cell_, logger);
    } else if (!experiment_.IsRotationIndexing() && result.consensus_cell) {
        result.other_cell_form = LeaveOutMinorCellForm(outcomes, *result.consensus_cell,
                                                       experiment_.GetIndexingSettings(), logger);
    }
    if (result.other_cell_form && result.other_cell_form->left_out > 0) {
        // The cell written is the mean over the frames merged, not over the other form's as well.
        result.consensus_cell = indexer->GetConsensusUnitCell();
        end_msg.unit_cell = result.consensus_cell;
    }
    size_t ice_flagged = 0, ice_total = 0;
    {
        int64_t n_all = 0, n_low = 0, n_over = 0, n_over_low = 0, n_ice = 0;
        for (size_t o = 0; o < outcomes.size(); ++o) {
            if (outcomes[o].Empty())   // a frame left out above counts nothing
                continue;
            const FrameCounts &c = counts[o];
            n_all += c.all; n_low += c.low; n_over += c.over; n_over_low += c.over_low; n_ice += c.on_ice;
        }
        result.integrated_reflections += n_all;
        result.integrated_reflections_low_res += n_low;
        result.overloaded_reflections += n_over;
        result.overloaded_reflections_low_res += n_over_low;
        ice_flagged = n_ice;
        ice_total = n_all;
        if (result.integrated_reflections > 0)
            logger.Info("Overloads: {} of {} integrated reflections ({:.3f}%) held a saturated pixel, {:.3f}% of "
                        "the {} coarser than {:.0f} A", result.overloaded_reflections,
                        result.integrated_reflections,
                        100.0 * result.overloaded_reflections / result.integrated_reflections,
                        result.integrated_reflections_low_res > 0
                                ? 100.0 * result.overloaded_reflections_low_res / result.integrated_reflections_low_res
                                : 0.0,
                        result.integrated_reflections_low_res, OVERLOAD_LOW_RES_A);
    }

    ends_mark.Stop();
    if (experiment_.IsDetectIceRings() && integrated_ice_.size() > 1) {
        const auto found = std::count_if(integrated_ice_.begin(), integrated_ice_.end(),
                                         [](const SweepIce &si) { return si.found; });
        logger.Info("Ice-ring handling (joint merge): pooled over its {} sweeps, whose own runs found ice on {} of them",
                    integrated_ice_.size(), found);
    }
    if (experiment_.IsDetectIceRings() && !ice_present) {
        logger.Info("Ice-ring handling: measured ice score {:.2f} < {:.2f} and spot ratio {:.2f} < "
                    "{:.2f}, no ice detected - ice-ring handling skipped entirely",
                    ice_score.value_or(NAN), ice_min_score, ice_spot_ratio.value_or(NAN), ice_min_spot_ratio);
    } else if (flag_ice) {
        result.ice_rings_detected = true;
        result.ice_flagged_fraction = ice_total > 0 ? static_cast<double>(ice_flagged) / ice_total : 0.0;
        logger.Info("Ice-ring handling: ice score {:.2f} (gate {:.2f}), spot ratio {:.2f} (gate "
                    "{:.2f}); flagged {} of {} reflections on ice rings (half-width {:.3f} A^-1); "
                    "excluded from scaling, {}",
                    ice_score.value_or(NAN), ice_min_score, ice_spot_ratio.value_or(NAN),
                    ice_min_spot_ratio, ice_flagged, ice_total, ice_width,
                    experiment_.IsRotationIndexing() ? "merged ring by ring as each band allows" : "kept for merging");
    }

    // Scale the images and merge. Factored so it can run twice: first in P1 to give the
    // space-group search a merged dataset, then again in the determined space group so the
    // scaling sees symmetry equivalents and the final statistics are in the right symmetry.
    // (With a user-fixed space group it simply runs once, already in that symmetry.)
    struct ScaleMergeResult {
        std::vector<MergedReflection> merged;
        MergeStatistics statistics;
        // CC1/2 as measured before the correction surfaces (rotation) - the quantity the two-pass
        // quality guard in Run() compares the passes on. Equal to the reported CC1/2 wherever no
        // surface was fitted, which is every merge on the stills path.
        double cc_half_before_corrections = NAN;
        // The reference-range table and its ISa (--report-resolution); see ProcessResult.
        std::optional<MergeStatistics> reference_statistics;
        double reference_isa = 0.0;
        // The merge's fulls unmerged, for the .hkl (rotation, written merges only - see below).
        std::vector<ScaledFull> scaled_fulls;
    };
    // The reference path computes each image's G once (per-image scaling against the
    // reference); the scaling loop below is skipped, so G is stable across the two passes.
    // Smoothing it more than once would compound the correction, so do it only on the first
    // pass. The no-reference path recomputes G from scratch each pass and re-smooths correctly.

    // Rotation self-scaling + 3D combine + merge is done by the dedicated RotationScaleMerge (a single
    // allocate-once engine that recomputes partiality from the fitted mosaicity, combines the per-frame
    // partials, scales the fulls and merges; the whole hot path runs on the GPU when one is present).
    // Ingested once here (after ice flagging) and reused across both space-group passes; a fixed
    // (forced) mosaicity is handled by the recompute. The decay + absorption correction surfaces run as
    // post-scale-fulls stages (on by default, see ScalingSettings::CorrectionSurfaces); external-
    // reference scaling, the stills -B (per-image B-factor) and wedge refinement are unsupported here.
    // Re-seat the integrated reflections into a different setting of the SAME lattice, for the two
    // arms below. The change of basis is read straight off the two lattices: P[i][j] =
    // conv_real[i] . indexed_reciprocal[j] is the coefficient of the indexed cell's j-th axis in the
    // new cell's i-th axis, and indices transform with the axes, so it is also the matrix that takes
    // hkl across. Rounding it to integers - and declining when the residual is large - keeps it exact
    // even though the refined cell is not exactly LatticeSearch's Niggli cell.
    //
    // The per-image reflections and lattices are already in the _process.h5 by now - they go to file
    // as each image is processed, long before the group is known - so re-seating them here leaves the
    // stored ones in the OLD setting beside a cell in the new one. Accumulate the change of basis
    // (composed, in case more than one fires) and hand it to the writer, so the file says which setting
    // its per-image data are in and a reader can bring them across.
    gemmi::Mat33 stored_to_final;   // identity until something below re-seats
    const auto record_reindex = [&](const gemmi::Mat33 &m) {
        stored_to_final = m.multiply(stored_to_final);
        std::array<int32_t, 9> v{};
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j)
                v[3 * i + j] = static_cast<int32_t>(std::lround(stored_to_final.a[i][j]));
        end_msg.reindex_matrix = v;
    };
    const auto reindex_into = [&](const LatticeSearchResult &cand) {
        const Coord cv[3] = {cand.conventional.Vec0(), cand.conventional.Vec1(), cand.conventional.Vec2()};
        const Coord rs[3] = {end_msg.rotation_lattice->Astar(), end_msg.rotation_lattice->Bstar(),
                             end_msg.rotation_lattice->Cstar()};
        gemmi::Mat33 reindex;
        double reindex_res = 0.0;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                const double v = cv[i] * rs[j];
                reindex.a[i][j] = std::round(v);
                reindex_res = std::max(reindex_res, std::fabs(v - reindex.a[i][j]));
            }
        if (reindex_res >= 0.1)
            return false;
        for (auto &io : indexer->GetIntegrationOutcome()) {
            io.latt = io.latt.Multiply(reindex);
            io.ForEachReflection([&](auto &r) {
                const double h = r.h, k = r.k, l = r.l;
                r.h = static_cast<int16_t>(std::lround(reindex.a[0][0]*h + reindex.a[0][1]*k + reindex.a[0][2]*l));
                r.k = static_cast<int16_t>(std::lround(reindex.a[1][0]*h + reindex.a[1][1]*k + reindex.a[1][2]*l));
                r.l = static_cast<int16_t>(std::lround(reindex.a[2][0]*h + reindex.a[2][1]*k + reindex.a[2][2]*l));
            });
        }
        spec_same_ingest = false;
        result.consensus_cell = cand.conventional.GetUnitCell();
        result.consensus_centering = cand.centering;
        end_msg.unit_cell = result.consensus_cell;
        end_msg.rotation_lattice = end_msg.rotation_lattice->Multiply(reindex);
        end_msg.rotation_lattice_type = LatticeMessage{ .centering = cand.centering,
            .niggli_class = end_msg.rotation_lattice_type->niggli_class, .crystal_system = cand.system };
        result.rotation_lattice_type = end_msg.rotation_lattice_type;
        record_reindex(reindex);
        return true;
    };

    // The same for a change of basis of the SAME cell - a relabelling of its axes (CrystalSetting.h):
    // the integrated reflections, their lattices and the cell go across together.
    const auto reseat_integrated = [&](const gemmi::Op &cob) {
        const gemmi::Mat33 basis = BasisMatrix(cob);
        const gemmi::Op hkl = HklOperator(cob);
        // One image per task: each touches only its own outcome.
        auto &outcomes = indexer->GetIntegrationOutcome();
        ParallelFor(static_cast<int>(outcomes.size()), config_.nthreads, [&](int o) {
            auto &io = outcomes[o];
            io.latt = io.latt.Multiply(basis);
            io.ForEachReflection([&](auto &r) {
                const gemmi::Op::Miller h = hkl.apply_to_hkl({{r.h, r.k, r.l}});
                r.h = h[0]; r.k = h[1]; r.l = h[2];
            });
        });
        spec_same_ingest = false;
        result.consensus_cell = CellInBasis(*result.consensus_cell, cob);
        end_msg.unit_cell = result.consensus_cell;
        if (end_msg.rotation_lattice.has_value())
            end_msg.rotation_lattice = end_msg.rotation_lattice->Multiply(basis);
        record_reindex(basis);
    };

    // A space group the USER fixed carries its own Bravais lattice, and that is the setting its
    // reflections have to be indexed in - but the indexer answers to the metric, not to the group, and
    // LatticeSearch hands back the MOST symmetric setting the metric supports. A tetragonal-P lattice
    // therefore never comes back C-centred orthorhombic even though the same lattice has that setting,
    // and -S C222 on one merges with the C absence rule applied in the wrong frame: measured, half the
    // observations thrown away (2.14 M -> 1.08 M) and ISa 28.3 -> 24.6. Ask the character table for the
    // group's own class instead and re-seat the reflections into it.
    //
    // Two ways an indexed lattice can fail to carry the fixed group's Bravais lattice, and one
    // re-seating for both. The CENTRING can differ, as above. Or the centring can agree while the
    // METRIC does not - the axes permuted, a=37.909 b=78.031 c=77.594 declared P 41 21 2, which
    // needs a=b with the 4-fold along c. That one is invisible to a centring test and merges
    // anyway, in a frame the reflections are not in: measured, --mode scale -S P41212 on such a
    // run reports COMPLETENESS= 195.3.
    // A fixed group of lower symmetry than the lattice but with the same centring (-S P21 on an
    // orthorhombic-P lattice, say) satisfies both tests where it stands, merges correctly, and is
    // left alone. So is a group the RUN determined - it was determined FROM this lattice, and the
    // arm above and the check below are its handling; a de-novo run must behave exactly as it did.
    if (user_fixed_sg_ && end_msg.rotation_lattice.has_value() && end_msg.rotation_lattice_type.has_value()) {
        const gemmi::SpaceGroup &fixed_sg = *user_fixed_sg_;
        const char indexed_centering = end_msg.rotation_lattice_type->centering;
        const double violation = end_msg.unit_cell ? MetricViolation(*end_msg.unit_cell, fixed_sg) : 0.0;
        if (indexed_centering != fixed_sg.centring_type() || violation > MAX_METRIC_VIOLATION) {
            // A trigonal-P group sits on a hexagonal-P lattice; every other system names its own.
            const auto want_system = fixed_sg.crystal_system() == gemmi::CrystalSystem::Trigonal
                                     && fixed_sg.centring_type() == 'P'
                                   ? gemmi::CrystalSystem::Hexagonal : fixed_sg.crystal_system();
            // Search the PRIMITIVE cell. rotation_lattice is the conventional one and its centring
            // is carried beside it, but the character table is reached through a Niggli reduction
            // that takes whatever it is handed to be primitive - so a centred conventional cell
            // reduces as a lattice with the wrong point set. This arm is entered exactly when the
            // centrings differ, which includes every centred indexed lattice, so the distinction is
            // not academic: a C-centred orthorhombic conventional cell read as primitive is itself a
            // perfectly good oP metric, and -S P212121 on one would match, reindex by the identity
            // and merge in a group whose absence rule deletes half the reflections that exist.
            // The other lattice arithmetic in this file goes through ToPrimitive for the same reason.
            const auto cand = LatticeSearchForClass(
                    end_msg.rotation_lattice->ToPrimitive(indexed_centering), want_system,
                    fixed_sg.centring_type());
            if (cand && reindex_into(*cand)) {
                const auto &uc = *result.consensus_cell;
                logger.Info("Reindexed the indexed {}-centred lattice (metric violation {:.3f} against "
                            "the group's own operators) into the {}-centred setting the fixed space "
                            "group {} needs: a={:.3f} b={:.3f} c={:.3f} alpha={:.2f} beta={:.2f} "
                            "gamma={:.2f}", indexed_centering, violation, cand->centering,
                            fixed_sg.xhm(), uc.a, uc.b, uc.c, uc.alpha, uc.beta, uc.gamma);
            }
        }
    }

    // ...and which of its settings. The centring and the metric are now the group's, but where the
    // group's axes are not all alike - P 21 21 2 has its pure two-fold on c - the metric cannot
    // say which axis of the cell is which: an orthorhombic cell ordered by length puts the pure
    // axis wherever its length puts it, and merging there applies the screw absences to the wrong
    // rows and writes a wrong label. The absences say which, so they are asked, on every axial row
    // and zone of the integrated reflections (partials summed). A group all of whose settings on
    // this cell predict the same absences is left exactly where it is.
    if (user_fixed_sg_ && end_msg.rotation_lattice.has_value() && end_msg.rotation_lattice_type.has_value()
        && result.consensus_cell.has_value()
        && end_msg.rotation_lattice_type->centering == user_fixed_sg_->centring_type()
        && MetricViolation(*result.consensus_cell, *user_fixed_sg_) <= MAX_METRIC_VIOLATION) {
        std::map<std::array<int, 3>, std::pair<double, double>> summed;   // I and sigma^2 per index
        for (const auto &io : indexer->GetIntegrationOutcome())
            io.ForEachReflection([&](const auto &r) {
                if ((r.h == 0 || r.k == 0 || r.l == 0) && std::isfinite(r.I) && std::isfinite(r.sigma)
                    && r.sigma > 0.0f && !r.overloaded) {
                    auto &sum = summed[{r.h, r.k, r.l}];
                    sum.first += r.I;
                    sum.second += static_cast<double>(r.sigma) * r.sigma;
                }
            });
        std::vector<ReflectionZ> axial;
        axial.reserve(summed.size());
        for (const auto &[hkl, sum] : summed)
            axial.push_back({hkl, sum.first / std::sqrt(sum.second)});
        // With the cell given too, the setting is the user's: the cell goes onto the given cell's axes.
        // Where two lengths are within the 5% CellsCorrespond allows, more than one relabelling maps the
        // cell onto the given one, and the given axes are those of the nearest (the identity on a tie).
        gemmi::Op cob = gemmi::Op::identity();
        if (user_cell_) {
            const UnitCell &given = *user_cell_;
            double best = std::numeric_limits<double>::infinity();
            for (const gemmi::Op &op : CellMappingOperators(gemmi::UnitCell(*result.consensus_cell),
                                                            gemmi::UnitCell(given))) {
                const UnitCell m = CellInBasis(*result.consensus_cell, op);
                const double d = std::fabs(m.alpha - given.alpha) + std::fabs(m.beta - given.beta)
                                 + std::fabs(m.gamma - given.gamma)
                                 + 100.0 * (std::fabs(m.a - given.a) / given.a + std::fabs(m.b - given.b) / given.b
                                            + std::fabs(m.c - given.c) / given.c);
                if (d < best) {
                    best = d;
                    cob = op;
                }
            }
        } else
            cob = SeatGroupByAbsences(*result.consensus_cell, *user_fixed_sg_, axial);
        if (!(cob == gemmi::Op::identity())) {
            reseat_integrated(cob);
            const auto &uc = *result.consensus_cell;
            const std::string why = user_cell_
                ? std::string("the given cell puts them on other axes")
                : fmt::format("the absences on the {} axial and zonal reflections put them on other axes",
                              axial.size());
            logger.Info("The fixed space group {} names its symmetry elements by axis, and {} of this cell "
                        "than the indexing did: reindexed by {} to a={:.3f} b={:.3f} c={:.3f} alpha={:.2f} "
                        "beta={:.2f} gamma={:.2f}", user_fixed_sg_->xhm(), why,
                        IndexTriplet(HklOperator(cob)), uc.a, uc.b, uc.c, uc.alpha, uc.beta, uc.gamma);
        }
    }

    // The lattice a pass indexed has to carry the Bravais lattice of the group it merges in. Only a
    // group the USER fixed can fail that - one the pass determined for itself was determined FROM
    // this lattice - and the re-seating above has already had its chance to find a setting that
    // does. What comes out otherwise is not a merely suboptimal answer: the absence rule is applied
    // across a frame the reflections are not in, and the statistics stop being arithmetic (measured:
    // 173.5% complete on a triclinic-P lattice merged in C2, and an undefined R_meas on an F-centred
    // cubic one merged in a trigonal-P group).
    //
    // The two-pass second pass is flagged and not adopted rather than refused: its lattice comes from
    // a de-novo re-index at the post-refined geometry, and the first pass - whose lattice did carry
    // the group - is still there to go back to. A pass with nothing to fall back on refuses instead;
    // the group is the user's assertion, and quietly determining a different one would answer a
    // question that was not asked. Name the cell that WAS indexed so the user can act on it.
    if (user_fixed_sg_ && end_msg.rotation_lattice_type.has_value() && end_msg.unit_cell.has_value()) {
        const gemmi::SpaceGroup &fixed_sg = *user_fixed_sg_;
        // A PRIMITIVE group on a lattice indexed as centred is not that conflict: the reflections are
        // integrated on the conventional cell, so the group's frame is theirs and its arithmetic holds;
        // it only keeps the reflections the centring would extinguish. Whether those are absent is the
        // data's to say, and the user chose the group - so warn, and merge in it.
        const bool primitive_on_centred = fixed_sg.centring_type() == 'P'
                                          && end_msg.rotation_lattice_type->centering != 'P';
        if (primitive_on_centred) {
            const auto &uc = *end_msg.unit_cell;
            logger.Warning("The space group {} was fixed for this run and is primitive, but the indexing "
                           "found a {}-centred {} lattice (a={:.3f} b={:.3f} c={:.3f} alpha={:.2f} "
                           "beta={:.2f} gamma={:.2f}): merging in {} as asked. If the centring is real, "
                           "the reflections it extinguishes merge to noise; if they are only weak, a "
                           "pseudo-translation is the likely reason. Without -S the space-group search "
                           "decides it from the intensities",
                           fixed_sg.xhm(), end_msg.rotation_lattice_type->centering,
                           gemmi::crystal_system_str(end_msg.rotation_lattice_type->crystal_system),
                           uc.a, uc.b, uc.c, uc.alpha, uc.beta, uc.gamma, fixed_sg.xhm());
        }
        const bool centring_wrong = !primitive_on_centred
            && end_msg.rotation_lattice_type->centering != fixed_sg.centring_type();
        // The same two tests as the re-seating above, asked again now that it has had its chance.
        const double violation = MetricViolation(*end_msg.unit_cell, fixed_sg);
        if (centring_wrong || violation > MAX_METRIC_VIOLATION) {
            const auto &uc = *end_msg.unit_cell;
            const std::string why = centring_wrong
                ? fmt::format("its lattice is {}-centred and this crystal indexes as {}-centred",
                              fixed_sg.centring_type(), end_msg.rotation_lattice_type->centering)
                : fmt::format("this crystal's cell is not one the group's own operators leave "
                              "invariant (metric violation {:.3f}, tolerance {:.3f}) - the symmetry "
                              "axes do not run along the axes the group puts them on",
                              violation, MAX_METRIC_VIOLATION);
            if (prepass_result_) {
                logger.Warning("Two-pass: the second pass indexed a lattice the fixed space group {} "
                               "cannot describe - {} - so this pass will not be adopted",
                               fixed_sg.xhm(), why);
                result.lattice_conflicts_with_fixed_sg = true;
            } else {
                throw JFJochException(JFJochExceptionCategory::InputParameterInvalid, fmt::format(
                        "The space group {} was fixed for this run, but {}: the crystal indexes as a "
                        "{}-centred {} lattice (a={:.3f} b={:.3f} c={:.3f} alpha={:.2f} beta={:.2f} "
                        "gamma={:.2f}), and no setting of that lattice carries the group's. Merging in {} "
                        "would apply its symmetry to reflections that are not in its frame, so nothing it "
                        "reported would describe this crystal - a completeness above 100% is the usual "
                        "symptom. Re-run without a fixed space group to have it determined from the data, "
                        "or fix one whose lattice this crystal has.",
                        fixed_sg.xhm(), why, end_msg.rotation_lattice_type->centering,
                        gemmi::crystal_system_str(end_msg.rotation_lattice_type->crystal_system),
                        uc.a, uc.b, uc.c, uc.alpha, uc.beta, uc.gamma, fixed_sg.xhm()));
            }
        }
    }

    const auto &rot_ss = experiment_.GetScalingSettings();
    const bool is_rotation = experiment_.IsRotationIndexing();   // rotation indexing -> rotation scaling/merge
    std::optional<RotationScaleMerge> rsm;
    // The rocking width the answer's merge divides by (RotationScaleMerge::RockingWidths), decided once the
    // group is (below).
    int rocking_width_choice = 0;
    // Whether the answer's merge in the adopted group is the winner of the rocking widths (merge_widths).
    bool widths_merged = false;
    // Only the engine whose merge may be the answer carries the widths (below): the pre-pass, a sweep of
    // several and the side engines never decide on them.
    const bool rocking_width_hypotheses = is_rotation && !geometry_prepass;
    // The engine made again on the same frames (a change of basis, a corrected lattice): what the last one
    // took out of the data stays out (RotationScaleMerge::TakenOut), and the rocking width chosen stays.
    const auto remake_engine = [&] {
        RotationScaleMerge::TakenOut taken_out = rsm->GetTakenOut();
        rsm.emplace(experiment_, indexer->GetIntegrationOutcome(), result.consensus_cell,
                    static_cast<int>(config_.scaling_iter), config_.nthreads, logger, config_.observation_dump);
        rsm->SetGpuDevice(Card(0));
        rsm->SetTakenOut(std::move(taken_out));
        rsm->SetRockingWidthHypotheses(rocking_width_hypotheses);
        rsm->Ingest();
        if (rocking_width_choice < static_cast<int>(rsm->RockingWidths().size()))
            rsm->UseRockingWidth(rocking_width_choice);
    };
    std::optional<ScaleMergeResult> guard_merge;   // what the quality guard reads, where not the search merge
    std::optional<ScaleMergeResult> subset_merge;  // the pre-pass subset's, for a beam-centre arm (below)
    std::optional<PostRefineObservations> prepass_postrefine_obs;
    // The canonical pass's post-refinement gather, run beside the chain (see there): set once it has
    // read the reflections, which nothing may change before.
    std::shared_ptr<std::promise<void>> postrefine_gathered;
    std::shared_future<void> postrefine_gathered_future;
    // ... and it starts once the scaling engine has its copy of them: both read every reflection, and the
    // engine's ingest is what the chain waits for. Released after the ingest, or as this pass ends.
    std::promise<void> engine_ingested;
    const std::shared_future<void> engine_ingested_future = engine_ingested.get_future().share();
    struct ReleaseGather {
        std::promise<void> &p;
        bool done = false;
        void operator()() { if (!done) { done = true; p.set_value(); } }
        ~ReleaseGather() { (*this)(); }
    } release_gather{engine_ingested};
    // The rotation geometry post-refinement (see its call sites below for what it is for), in two
    // parts. prepare_post_refine reads the pass - the outcomes, the indexer, the scaling engine - and
    // returns the fit with everything it needs; fit_post_refine reads only that, so the canonical pass
    // can run it beside its merge chain (below).
    struct PostRefineJob {
        RotationIndexerResult rot;
        PostRefineSettings prs;
        PostRefineObservations obs;
    };
    // gather = false leaves the job's observations for the caller to gather.
    const auto prepare_post_refine = [&](size_t max_images = SIZE_MAX, bool gather = true)
            -> std::optional<PostRefineJob> {
        const auto &outcomes = indexer->GetIntegrationOutcome();
        if (geometry_prepass) {
            prepass_mosaicity_.assign(outcomes.size(), NAN);
            std::vector<float> fitted;
            for (size_t o = 0; o < outcomes.size(); ++o)
                if (outcomes[o].mosaicity_deg) {
                    prepass_mosaicity_[o] = *outcomes[o].mosaicity_deg;
                    fitted.push_back(*outcomes[o].mosaicity_deg);
                }
            // A pre-pass of part of the sweep has fitted nothing for the frames after it, and they are
            // predicted at the median of what it did fit, as the merge fills its own frames without a
            // fit. Left at the frame's own estimate alone, the second half of a small-molecule sweep
            // predicted a fifth fewer reflections and merged at R_meas 7.2 % against 5.2 %.
            if (!fitted.empty() && outcomes.size() < static_cast<size_t>(images_to_process)) {
                std::nth_element(fitted.begin(), fitted.begin() + fitted.size() / 2, fitted.end());
                prepass_mosaicity_.resize(images_to_process, fitted[fitted.size() / 2]);
            }
        }
        if (result.consensus_cell.has_value()) {
            auto rot = indexer->FinalizeRotationIndexing();
            indexer->RethrowIndexerError();
            if (rot && rot->axis) {
                if (geometry_prepass)
                    prepass_result_ = *rot;   // full result (lattice+geom+axis), for the supercell fallback
                PostRefineSettings prs;
                prs.crystal_system = rot->search_result.system;
                // The reflections were re-seated into the fixed space group's setting above, so the
                // lattice they are fitted against has to go across with them, in the class it is now
                // held to. Left in the indexer's setting, every index was another reflection's: on a
                // P-indexed lattice reseated into C2 the held-out residual started 5 orders of magnitude
                // above the bare run's, the fit never settled and the header's centre error stayed.
                if (end_msg.reindex_matrix) {
                    rot->lattice = rot->lattice.Multiply(stored_to_final);
                    prs.crystal_system = end_msg.rotation_lattice_type->crystal_system;
                }
                prs.num_threads = static_cast<int>(config_.nthreads);
                prs.refine_geometry = true;
                prs.distance_fixed = config_.hold_detector_distance;
                prs.beam_fixed = config_.hold_beam_center;
                // Only a pass still at the file's distance can hold it as a hypothesis; a pass
                // that has walked off it (the geometry walk in RunAllPasses) is past that question.
                prs.distance_at_header = !std::isfinite(header_distance_mm_)
                        || std::fabs(experiment_.GetDetectorDistance_mm() - header_distance_mm_)
                           < 1e-3 * header_distance_mm_;
                // The centre the pre-scan measured, where the fit was precise enough to be used as
                // a centre at all (MAX_BEAM_CENTER_SIGMA_PXL). It does
                // not move the geometry - it only tells the bound on step B's beam move where else
                // the centre is independently believed to be.
                JoinBeamCenterCapture();
                if (measured_beam_center_
                    && measured_beam_center_->sigma_pxl <= std::max(MAX_BEAM_CENTER_SIGMA_PXL,
                                                                    BeamCenterNeed_pxl(experiment_)))
                    prs.measured_beam_px = std::array<double, 2>{
                        static_cast<double>(measured_beam_center_->beam_x_pxl),
                        static_cast<double>(measured_beam_center_->beam_y_pxl)};
                // The first pass's own geometry, not the header's. The outcomes being post-refined
                // were integrated at it, and step B starts from that tilt (and holds it unless freeing
                // it pays on the held-out reflections) while it fits the beam and the distance - so
                // handing it the header tilt fits a beam that has to absorb a tilt error the images do
                // not have, and the answer describes neither geometry.
                //
                // On the pre-pass the observations were gathered right after Ingest (see there) and
                // the scaling engine is finished - nothing after this point reads it on that pass
                // (the search and the reference re-merge run only on the canonical one) - so it is
                // freed BEFORE the fit: the engine holds about twice the partial payload again,
                // and with it gone the fit no longer sits on the pass's memory peak. An engine that
                // read the reflections in its merges left the gather to here, and from here nothing
                // on the pass reads them either: each image's is handed back as it is gathered.
                const bool release = geometry_prepass && rsm && config_.reference_data.empty();
                if (prepass_postrefine_obs || release)
                    rsm.reset();
                auto pr_obs = prepass_postrefine_obs
                        ? std::move(*prepass_postrefine_obs)
                        : gather ? GatherPostRefineObservations(indexer->GetIntegrationOutcome(),
                                                                config_.nthreads,
                                                                /*release_reflections=*/release, logger,
                                                                max_images)
                                 : PostRefineObservations{};
                prepass_postrefine_obs.reset();
                return PostRefineJob{*rot, prs, std::move(pr_obs)};
            }
        }
        return std::nullopt;
    };
    const auto fit_post_refine = [this, &result = p.result, geometry_prepass = p.geometry_prepass]
            (PostRefineJob job, Logger &logger, std::vector<std::string> &notes) {
        const auto &rot = job.rot;
        const auto pr = PostRefineRotationGeometry(std::move(job.obs), *rot.axis,
                                                   rot.geom, rot.lattice, job.prs, logger);
        result.post_refine = pr;
        if (pr.ok && pr.detector_refined) {
            // Store, don't apply: this pass continues to write its own (header-geometry) output;
            // Run() applies the refined geometry before the second pass.
            prepass_detector_geometry_ = std::array<float, 5>{
                static_cast<float>(pr.beam_x_after_px),
                static_cast<float>(pr.beam_y_after_px),
                static_cast<float>(pr.distance_after_mm),
                static_cast<float>(pr.rot1_after_rad),
                static_cast<float>(pr.rot2_after_rad)};
            logger.Info("Two-pass: post-refined detector geometry (distance {:.3f} mm, "
                        "beam {:.2f},{:.2f} px, tilt {:.4f},{:.4f} deg) - {}",
                        pr.distance_after_mm, pr.beam_x_after_px, pr.beam_y_after_px,
                        pr.rot1_after_rad * 180.0 / PI,
                        pr.rot2_after_rad * 180.0 / PI,
                        geometry_prepass ? "it will drive the second integration pass"
                                         : "what the fit still asks for at the geometry "
                                           "this pass ran at");
            notes.push_back(fmt::format("{}: {:.2f} mm, beam {:.1f}, {:.1f}",
                             geometry_prepass ? "geometry refined" : "post-refinement asks",
                             pr.distance_after_mm, pr.beam_x_after_px, pr.beam_y_after_px));
        } else {
            logger.Info("Two-pass: geometry post-refine committed no detector change{}",
                        geometry_prepass ? " - the second pass reproduces the first" : "");
            notes.push_back("geometry post-refinement: no detector change committed");
        }
        // The goniometer rotation scale in pr is only a fit: RunAllPasses walks it to its
        // fixed point and decides it on the validation frames of the whole sweep
        // (WalkRotationScale). It does not ride on pr.ok - the crystals that have a stage
        // fault are exactly the ones whose cell and detector steps do NOT pass, because the
        // angle error is what their residual is made of.
    };
    const auto post_refine_geometry = [&] {
        TimingMark mark(logger, "post-refinement");
        if (auto job = prepare_post_refine()) {
            std::vector<std::string> notes;
            fit_post_refine(std::move(*job), logger, notes);
            for (const auto &note : notes)
                Note(note);
        }
    };
    // On a CANONICAL pass the post-refinement only measures (see below), and it reads nothing the
    // scaling engine produces: the reflections' hkl, I, sigma and positions are final once the
    // images are integrated, and the engine writes back per-frame fields only. So it is gathered
    // here, beside the engine's ingest, and fitted beside the merges that follow.
    // The quality guard judges a refined pass against the pre-pass on the search merge, and a
    // pre-pass that integrated only the first part of the sweep merged only that part. Against
    // it a merge of the whole sweep holds more reflections, more signal and more of the axial
    // rows for no reason but the frames, and the guard could never find it worse. So the guard
    // reads this pass's own integration of the same frames, merged the way the pre-pass merged
    // them. It only reads the outcomes (the per-frame scale is not written back), and so does the
    // post-refinement, so it runs beside it; its log lines are held and replayed where it is used.
    const bool merge_first_part = is_rotation && quality_guard_pass1_ && prepass_images < images_to_process
            && !experiment_.GetRefineRotationWedgeInScaling() && !rot_ss.GetRotationWedgeForScaling().has_value();
    // With two GPUs or more the guard's merge has an engine of its own on the second card, and the
    // main engine does not wait for it: its ingest and first merge run beside the guard's merge. With
    // one, the guard's merge runs first and the main engine waits for the card (see below). The
    // guard reads the outcomes only while it ingests - the first merge writes per-frame fields back
    // into them (mosaicity among them, which the ingest reads) - so that merge holds its write-back
    // until the guard has ingested, and nothing else waits. Neither merge reads anything the other
    // writes, and on cards of one model a merge gives the same bits on either, so this changes only
    // when the guard runs.
    const bool guard_on_second_gpu = get_gpu_count() >= 2;
    std::promise<void> guard_ingested;
    Logger guard_log = Logger::Buffered();
    const auto merge_guard = [&] {
        TimingMark mark(guard_log, "merge quality guard (pre-pass frames)");
        std::optional<RotationScaleMerge> first_part_rsm;
        {
            // Set however the ingest ends, also when taking the card or making the engine fails before it: a
            // guard that failed rethrows from its future, later.
            struct Ingested { std::promise<void> &p; ~Ingested() { p.set_value(); } } ingested{guard_ingested};
            if (guard_on_second_gpu)
                pin_gpu(Card(1));   // the card and its NUMA node, as an image-loop worker has them
            first_part_rsm.emplace(experiment_, indexer->GetIntegrationOutcome(), result.consensus_cell,
                                   static_cast<int>(config_.scaling_iter), config_.nthreads, guard_log);
            first_part_rsm->SetFrameLimit(prepass_images);
            first_part_rsm->SetWriteBackPerFrameScale(false);
            if (guard_on_second_gpu)
                first_part_rsm->SetGpuDevice(Card(1));
            first_part_rsm->Ingest();
        }
        first_part_rsm->SetExportScaledFulls(false);
        first_part_rsm->SetFrenchWilson(false);
        auto r = first_part_rsm->Run(!experiment_.GetGemmiSpaceGroup().has_value(),
                                    /*full_stats=*/false, /*measure_cc_before_corrections=*/true);
        return ScaleMergeResult{std::move(r.merged), std::move(r.statistics), r.cc_half_before_corrections};
    };
    // What the host holds from here on (HostMemory.h): the reflections, and beside them the engines below.
    // The counts are known now, before anything is ingested, so each concurrency below is decided on them:
    // where two pieces of work would not fit the host budget together, one waits for the other. None of
    // them reads anything another writes while it runs (see each), so only the order changes.
    size_t n_reflections = 0, n_reflections_guard = 0, reflection_bytes = 0;
    {
        const auto &outcomes = indexer->GetIntegrationOutcome();
        for (size_t o = 0; o < outcomes.size(); ++o) {
            n_reflections += outcomes[o].Size();
            reflection_bytes += outcomes[o].reflections.size() * sizeof(Reflection)
                                + outcomes[o].stills.size() * sizeof(StillReflection);
            if (static_cast<int64_t>(o) < prepass_images)
                n_reflections_guard += outcomes[o].Size();
        }
    }
    const auto host_gb = [](size_t bytes) { return static_cast<double>(bytes) / 1e9; };
    // ... and what the large per-worker buffers of the model's steps, and any beside the merge, are held
    // against: the same budget, less this (HostWorkerPool::Held), so the two together never claim more.
    HostWorkerPool::Held host_held(HostWorkerPool::Instance(), reflection_bytes);
    std::future<ScaleMergeResult> guard_ahead;
    if (merge_first_part && !(postrefine_probe_ && !geometry_prepass && postrefine_probe_only_)) {
        // The guard's merge runs beside the main engine's ingest. Where an engine of the guard's frames and
        // one of all the frames would not fit the budget together - counted at the most an engine of that
        // many reflections can hold - the guard merges first, on its own, and the ingest starts after it.
        const bool on_gpu = get_gpu_count() > 0;
        const size_t beside = reflection_bytes + RotationScaleMerge::HostBytesBound(n_reflections_guard, on_gpu)
                              + RotationScaleMerge::HostBytesBound(n_reflections, on_gpu);
        if (beside <= host_budget_ || guard_on_second_gpu)
            guard_ahead = std::async(std::launch::async, merge_guard);
        else {
            logger.Info("Host memory: the quality guard's merge and this pass's ingest need up to {:.1f} GB side by "
                        "side, over the {:.1f} GB budget - the guard merges first", host_gb(beside), host_gb(host_budget_));
            guard_merge = merge_guard();
        }
    }
    // The scaling engine's ingest reads the outcomes and nothing else either, so its host half runs
    // beside the post-refinement too; with one GPU the device half waits for the guard to hand the
    // card back.
    Logger engine_log = Logger::Buffered();
    std::future<void> engine_ahead;
    if (is_rotation && postrefine_probe_ && !geometry_prepass && !postrefine_probe_only_
        && !experiment_.GetRefineRotationWedgeInScaling() && !rot_ss.GetRotationWedgeForScaling().has_value())
        engine_ahead = std::async(std::launch::async, [&] {
            rsm.emplace(experiment_, indexer->GetIntegrationOutcome(), result.consensus_cell,
                        static_cast<int>(config_.scaling_iter),
                        config_.nthreads, engine_log, config_.observation_dump);
            rsm->SetGpuDevice(Card(0));
            rsm->SetRockingWidthHypotheses(rocking_width_hypotheses);
            rsm->IngestHost();
        });
    // The canonical pass that is the promoted arm of the metric-symmetry check (RefinedPasses): the
    // comparison reads the held-out residual of a post-refinement on the frames the demoted arm
    // integrated, so that fit runs here, before the merge, and the pass stops if the demoted arm
    // realised the lower residual. The fit only measures and leaves nothing on the run; otherwise the
    // pass goes on exactly as the canonical pass it is, measuring its own post-refinement over all
    // the frames where it measures one anyway (postrefine_probe_).
    const bool lattice_arm_asked = lattice_arm_check_ && !lattice_arm_check_->asked && !geometry_prepass
                                   && is_rotation && !postrefine_probe_only_;
    if (lattice_arm_asked) {
        LatticeArmCheck &arm = *lattice_arm_check_;
        arm.asked = true;
        const auto arm_fit = [&](size_t max_images) -> std::optional<PostRefineResult> {
            TimingMark mark(logger, "post-refinement (metric-symmetry arm)");
            auto job = prepare_post_refine(max_images);
            if (!job)
                return std::nullopt;
            return PostRefineRotationGeometry(std::move(job->obs), *job->rot.axis, job->rot.geom,
                                              job->rot.lattice, job->prs, logger);
        };
        arm.promoted = arm_fit(arm.prepass_frames ? static_cast<size_t>(prepass_images) : SIZE_MAX);
        if (!cancelled_ && arm.promoted && arm.demoted) {
            arm.lost = HeldOutResidualFell(*arm.promoted, *arm.demoted);
            // Decided on the start of the sweep, a near tie is re-checked on all of it once the run is
            // over (RefinedPasses), against this pass's own fit over every frame, taken while its
            // reflections are still here. The margin is the residual's distance from the line
            // HeldOutResidualFell draws, against the noise that draws it.
            const double noise = std::hypot(arm.promoted->held_out_before_se, arm.demoted->held_out_before_se);
            const double margin = arm.promoted->held_out_before - arm.demoted->held_out_before - noise;
            arm.near_tie = arm.prepass_frames && std::isfinite(noise)
                           && std::abs(margin) <= FirstPassRun::NEAR_TIE_SIGMA * noise;
            logger.Info("Metric-symmetry check: on the first {} images the held-out residual is {:.3e} +- {:.1e} "
                        "as the promoted class against {:.3e} +- {:.1e} as the demoted one{}",
                        arm.prepass_frames ? prepass_images : images_to_process,
                        arm.promoted->held_out_before, arm.promoted->held_out_before_se,
                        arm.demoted->held_out_before, arm.demoted->held_out_before_se,
                        arm.near_tie ? " - a near tie, re-checked on all the frames after the run" : "");
            if (arm.near_tie)
                arm.promoted_all = arm_fit(SIZE_MAX);
        }
        if (arm.lost) {
            if (census_future.valid())
                census_future.wait();
            result.processing_time_s = std::chrono::duration<double>(
                    std::chrono::steady_clock::now() - start_time).count();
            logger.Info("Metric-symmetry check: {} images integrated and post-refined in {:.2f} s - the "
                        "demoted class realises the lower held-out residual, so this pass does not merge",
                        result.images_processed, result.processing_time_s);
            if (!writer)
                return true;
        }
    }
    if (postrefine_probe_ && !geometry_prepass && is_rotation && !postrefine_probe_only_
        && !(lattice_arm_asked && lattice_arm_check_->lost)) {
        // Nothing in the merge chain reads the fit (RunAllPasses does, after RunPipeline has joined
        // it), so it runs beside the chain, and so does the gather before it: the gather reads only
        // the reflections, which nothing changes until the chain re-indexes them in place once the
        // space group is settled - and the chain waits for the gather (postrefine_gathered) before
        // its search. The speculative probe the fit may start runs beside the chain too; the probe's
        // copy of the run is taken now, as the chain goes on to change the run's members.
        TimingMark mark(logger, "post-refinement observations");
        if (auto job = prepare_post_refine(SIZE_MAX, /*gather=*/false)) {
            std::shared_ptr<Rugnux> probe_run;
            if (speculate_geometry_probe_)
                probe_run = std::make_shared<Rugnux>(*this);
            postrefine_gathered = std::make_shared<std::promise<void>>();
            postrefine_gathered_future = postrefine_gathered->get_future().share();
            p.postrefine_ahead = std::async(std::launch::async,
                    [this, &p, fit_post_refine, job = std::move(*job), probe_run,
                     gathered = postrefine_gathered, engine_ingested_future]() mutable {
                {
                    // Set however the gather ends: a gather that failed rethrows from the future, later.
                    struct Gathered { std::promise<void> &p; ~Gathered() { p.set_value(); } } done{*gathered};
                    engine_ingested_future.wait();
                    TimingMark gather_mark(p.postrefine_log, "post-refinement gather");
                    job.obs = GatherPostRefineObservations(p.indexer->GetIntegrationOutcome(), config_.nthreads,
                                                           /*release_reflections=*/false, p.postrefine_log);
                }
                TimingMark fit_mark(p.postrefine_log, "post-refinement");
                fit_post_refine(std::move(job), p.postrefine_log, p.postrefine_notes);
                fit_mark.Stop();
                if (probe_run && !cancelled_ && prepass_detector_geometry_ && p.result.post_refine
                    && p.result.post_refine->detector_refined && !p.result.post_refine->large_move)
                    StartSpeculativeGeometryProbe(probe_run, *prepass_detector_geometry_);
            });
        }
    }
    if (postrefine_probe_ && !geometry_prepass && is_rotation && postrefine_probe_only_) {
        post_refine_geometry();
        if (speculate_geometry_probe_ && !cancelled_ && prepass_detector_geometry_ && result.post_refine
            && result.post_refine->detector_refined && !result.post_refine->large_move)
            StartSpeculativeGeometryProbe(std::make_shared<Rugnux>(*this), *prepass_detector_geometry_);
        // A pass the lattice arms run to compare two Bravais classes has now produced the only
        // thing the comparison reads - the held-out residual of the fit just measured. Stop here
        // rather than scale, search, fit surfaces and merge for a result nothing looks at.
        result.processing_time_s = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - start_time).count();
        logger.Info("Probe pass: {} images integrated and post-refined in {:.2f} s "
                    "(the comparison reads the post-refinement only, so this pass does not merge)",
                    result.images_processed, result.processing_time_s);
        return true;
    }
    // A pass RunAllPasses re-runs at the fixed radius for a starved background ring: its merge,
    // search and files are all replaced by the re-run's, and what anything reads from it - the
    // post-refinement and validation evidence above, and bkg_starved_fraction_ - is in hand. The
    // pass after it starts from the group the run was asked for (top of RunPipeline), so the
    // space group this pass would have determined is not carried either. Not with a _process.h5
    // writer open: that file is written whole by every pass that opens it.
    if (rerun_if_starved_ && !writer && !cancelled_ && bragg_adaptive_ && bkg_starved_fraction_
        && *bkg_starved_fraction_ > spot_width::BKG_STARVED_MAX_FRACTION) {
        if (census_future.valid())
            census_future.wait();
        result.processing_time_s = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - start_time).count();
        logger.Info("Starved pass: {} images integrated in {:.2f} s - {:.2f}% of the reflections "
                    "lost their background ring, so this pass is re-run at the fixed radius and "
                    "does not merge", result.images_processed, result.processing_time_s,
                    100.0 * *bkg_starved_fraction_);
        return true;
    }
    // The all-observation arm of the space-group search (below) is the same ingest merged with the
    // Lorentz filter off. No merge depends on the merges made before it (RotationScaleMerge::RunArm),
    // so it is merged on a copy of the engine, started here and read where the search needs it: beside
    // the P1 merge, the re-scaled search merge and the first arm. Started whenever the search will run;
    // a search that turns out not to need it (no point group from the first arm) does not read it.
    // Declared before the future, which waits for the merge when it goes, so the engine outlives it.
    std::unique_ptr<RotationScaleMerge> rsm_all;
    // What the merges said they hold of the engine's card (GPUMerge::Holds), for the rocking-width candidates merged
    // beside the answer's engine (below). The all-observations arm and the merges ahead on other cards are counted
    // there, each as a merge of its own.
    size_t merge_holds_bytes = 0;
    std::deque<GPUMerge> merges_on_other_cards;
    const auto merge_on_other_card = [&](int32_t card, size_t bytes) { merges_on_other_cards.emplace_back(card).Holds(bytes); };
    // The final merge made ahead: copies of the engine merging, beside the P1 merges, the search and the
    // decisions, in the groups the run is expected to adopt - the one a search of the geometry pre-pass's
    // merge predicted (predicted_groups_), and the first arm's where that differs - each on a spare card
    // (cards_ahead). Taken where the decision lands on that group on this ingest: no merge depends on the
    // merges before it (RunArm), so it is the merge the engine would make. A decision that re-indexes the
    // reflections clears spec_same_ingest. A deque, so that a second one does not move the first under its
    // thread; declared before anything a merge reads, as rsm_all.
    struct MergeAhead {
        gemmi::SpaceGroup group;
        std::unique_ptr<RotationScaleMerge> rsm;
        Logger log = Logger::Buffered();
        // Where it is a light merge, the rocking widths are merged ahead after it as merge_widths merges them at
        // its resolution: the single width on this engine, each candidate on a copy of its own (merge_ahead).
        std::vector<std::unique_ptr<RotationScaleMerge>> width_copies;
        std::deque<Logger> width_logs;
        std::atomic<bool> widths_wanted{true};   // false once the run adopts another group
        struct Made {
            RotationScaleMerge::Result merge;
            // ... with the intensity statistics for the centre on it (below), which read that merge alone.
            CentreOfSymmetryResult centre;
            std::vector<std::optional<RotationScaleMerge::Result>> widths;   // by width, empty where not made
        };
        std::future<Made> ahead;
        bool light = false;   // a light merge, for the resolution the widths are merged at (merge_widths)
    };
    // Where the widths are merged at the adopted group, with that merge the answer's (merge_widths).
    const auto widths_at_adoption = [&] {
        return rsm && !geometry_prepass && !config_.sweep_member && rsm->RockingWidths().size() > 1;
    };
    std::deque<MergeAhead> merges_ahead;
    std::vector<int32_t> cards_ahead;   // the cards one may go on, in the order they are taken (below)
    // The cards the rocking-width candidates merged ahead may go on, with the engines of the run each holds, and
    // how many more engines the host budget holds for them (below).
    std::vector<CardRoom> rooms_ahead;
    size_t host_copies_ahead = 0;
    const auto merge_ahead = [&](const gemmi::SpaceGroup &g) {
        MergeAhead &m = merges_ahead.emplace_back();
        m.group = g;
        m.rsm = rsm->CloneIngest(cards_ahead[merges_ahead.size() - 1], m.log);
        // As scale_and_merge sets them for the merge that may be written.
        m.rsm->SetExportScaledFulls(write_output && config_.write_merged);
        m.rsm->SetExportScaledFullsUncut(config_.sweep_member);
        m.rsm->SetFrenchWilson(false);
        m.rsm->IngestDevice(&*rsm);
        m.light = widths_at_adoption();
        m.rsm->SetLight(m.light);
        // The candidates' copies, made here from this engine as merge_widths makes them, and only where every
        // candidate has one, as merge_widths gives them where the cards hold them: a copy merging two widths makes
        // the second with the first one's per-frame scale choice (RotationScaleMerge::RunChoice). Placed as
        // merge_widths places its copies, on card totals and engine counts only.
        std::vector<int> candidates;
        for (int w = 1; m.light && w < static_cast<int>(rsm->RockingWidths().size()); ++w)
            if (RockingWidthCandidate(rsm->RockingWidths(), w))
                candidates.push_back(w);
        constexpr size_t CARD_BYTES_RESERVED = size_t(3) << 30;
        const auto copy_cards = RockingWidthCopyCards(rooms_ahead, std::min(candidates.size(), host_copies_ahead),
                                                      rsm->DeviceBytes(), CARD_BYTES_RESERVED);
        if (!candidates.empty() && copy_cards.size() == candidates.size()) {
            for (const int32_t card : copy_cards) {
                std::find_if(rooms_ahead.begin(), rooms_ahead.end(), [card](const CardRoom &r) { return r.card == card; })->engines++;
                --host_copies_ahead;
                if (p.gpu_merge)
                    merge_on_other_card(card, rsm->DeviceBytes());
                m.width_copies.push_back(rsm->CloneIngest(card, m.width_logs.emplace_back(Logger::Buffered())));
                m.width_copies.back()->IngestDevice(&*rsm);
            }
            std::string on_cards;
            for (const int32_t card : copy_cards)
                on_cards += (on_cards.empty() ? "" : ", ") + std::to_string(card);
            logger.Debug("Final merge ahead: in {}, the rocking widths after it, the {} candidates on cards {}", g.xhm(),
                         candidates.size(), on_cards);
        }
        m.ahead = std::async(std::launch::async, [&m, candidates, nthreads = config_.nthreads] {
            pin_gpu(m.rsm->GetGpuDevice());
            TimingMark mark(m.log, "merge " + m.group.short_name() + " (ahead)");
            MergeAhead::Made made;
            made.merge = m.rsm->Run(/*for_search=*/false, /*full_stats=*/true,
                                    /*measure_cc_before_corrections=*/false, &m.group);
            mark.Stop();
            if (!m.light)
                made.centre = AnalyzeCentreOfSymmetry(made.merge.merged, m.group, nthreads);
            if (m.width_copies.empty() || !m.widths_wanted)
                return made;
            // The light merge made the per-frame scale choice; every width merges with it (as merge_widths' copies,
            // taken after its light merge, do).
            for (const auto &c : m.width_copies)
                c->TakeScalePartialsChoice(*m.rsm);
            // The widths as merge_widths merges them: cut at this merge's resolution, side by side, in this group.
            TimingMark widths_mark(m.log, "rocking width hypotheses (ahead)");
            std::vector<RotationScaleMerge *> engines{m.rsm.get()};
            for (const auto &c : m.width_copies)
                engines.push_back(c.get());
            for (size_t e = 0; e < engines.size(); ++e) {
                engines[e]->SetLight(false);
                engines[e]->SetExportScaledFulls(true);
                engines[e]->SetExportScaledFullsUncut(false);
                engines[e]->SetDMinLimit(made.merge.statistics.overall.d_min);
                engines[e]->UseRockingWidth(e == 0 ? 0 : candidates[e - 1]);
            }
            std::vector<std::future<RotationScaleMerge::Result>> beside;
            for (size_t e = 1; e < engines.size(); ++e)
                beside.push_back(std::async(std::launch::async, [&m, engine = engines[e]] {
                    pin_gpu(engine->GetGpuDevice());
                    return engine->Run(/*for_search=*/false, /*full_stats=*/true,
                                       /*measure_cc_before_corrections=*/false, &m.group);
                }));
            made.widths.resize(m.rsm->RockingWidths().size());
            try {
                made.widths[0] = m.rsm->Run(/*for_search=*/false, /*full_stats=*/true,
                                            /*measure_cc_before_corrections=*/false, &m.group);
                for (size_t k = 0; k < candidates.size(); ++k)
                    made.widths[candidates[k]] = beside[k].get();
            } catch (const std::exception &e) {
                // Merged again after the decision, where any failure is handled as it is there.
                m.log.Info("Rocking widths merged ahead: {} - they are merged again in the group adopted", e.what());
                made.widths.clear();
            }
            return made;
        });
    };
    Logger all_arm_log = Logger::Buffered();
    std::future<RotationScaleMerge::Result> all_arm_ahead;
    const auto start_all_arm = [&rsm_all, &all_arm_log] {
        return std::async(std::launch::async, [&rsm_all, &all_arm_log] {
            pin_gpu(rsm_all->GetGpuDevice());   // the card and its NUMA node, as the guard's merge has them
            TimingMark mark(all_arm_log, "merge P1, all observations");
            auto r = rsm_all->Run(/*for_search=*/true, /*full_stats=*/true,
                                  /*measure_cc_before_corrections=*/false);
            // This engine merges once: what is left for it to do is the write-back of its
            // per-frame scales, so its observations and its merge's working arrays go now,
            // rather than through the search the others are about to run.
            rsm_all->ReleaseAllButPerFrameScale();
            return r;
        });
    };
    if (is_rotation) {
        if (experiment_.GetRefineRotationWedgeInScaling()
            || rot_ss.GetRotationWedgeForScaling().has_value())
            throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                                  "Rotation scaling/merging (RotationScaleMerge) does not support "
                                  "wedge refinement");
        if (merge_first_part)
            logger.Info("Two-pass: the quality guard reads this pass's merge of the first {} images, "
                        "the ones the pre-pass integrated", prepass_images);
        // A geometry pre-pass that a beam-centre arm follows merges the pre-pass subset as well - the
        // frames that arm integrates first - for the two centres to be compared on the same frames
        // (RunAllPasses). The other frames are taken out of the outcomes while its engine ingests, and
        // it is merged before this pass's own engine is on the card. The run made again compares
        // the two on all the frames.
        if (geometry_prepass && beam_center_alternative_ && !measured_centre_arm_ && !decide_all_late_) {
            TimingMark mark(logger, "search merge (pre-pass subset)");
            auto &outcomes = indexer->GetIntegrationOutcome();
            const std::vector<bool> subset = PrepassSubset(prepass_images);
            std::vector<IntegrationOutcome> held(outcomes.size());
            const auto swap_others = [&] {
                for (size_t o = 0; o < outcomes.size(); ++o)
                    if (o >= subset.size() || !subset[o])
                        std::swap(held[o], outcomes[o]);
            };
            RotationScaleMerge subset_rsm(experiment_, outcomes, result.consensus_cell,
                                          static_cast<int>(config_.scaling_iter), config_.nthreads, logger);
            subset_rsm.SetWriteBackPerFrameScale(false);
            swap_others();
            try {
                subset_rsm.Ingest();
            } catch (...) {
                swap_others();
                throw;
            }
            swap_others();
            subset_rsm.SetExportScaledFulls(false);
            subset_rsm.SetFrenchWilson(false);
            auto r = subset_rsm.Run(!experiment_.GetGemmiSpaceGroup().has_value(),
                                    /*full_stats=*/false, /*measure_cc_before_corrections=*/true);
            subset_merge = ScaleMergeResult{std::move(r.merged), std::move(r.statistics), r.cc_half_before_corrections};
        }
        // A reference MTZ is allowed for rotation: it fixes the space group / cell (on the CLI) and
        // resolves the indexing ambiguity (below), but is NOT used to scale - the rotation merge stays
        // self-consistent.
        if (engine_ahead.valid())
            engine_ahead.get();
        else {
            rsm.emplace(experiment_, indexer->GetIntegrationOutcome(), result.consensus_cell,
                        static_cast<int>(config_.scaling_iter),
                        config_.nthreads, engine_log, config_.observation_dump);
            rsm->SetGpuDevice(Card(0));
            rsm->SetRockingWidthHypotheses(rocking_width_hypotheses);
            rsm->IngestHost();
        }
        // With one card the guard's merge has the card to itself first.
        if (merge_first_part && !guard_on_second_gpu) {
            if (!guard_merge)
                guard_merge = guard_ahead.valid() ? guard_ahead.get() : merge_guard();
            guard_log.ReplayInto(logger);
        }
        rsm->IngestDevice();
        const int32_t cards = get_gpu_count();
        // On a card of its own from three cards up (card 0 has this engine, card 1 the quality guard's
        // and the speculative passes). Otherwise on the last card, beside the engine already there -
        // this one, or the guard's, which merges at most as many observations - and only where two
        // engines of this size fit the card's memory, judged on its total, not on what happens to be
        // free: the answer must not depend on the moment. What else stays on the card meanwhile - the
        // context, the run's indexers - was measured at up to 2.3 GB; a speculative pass running beside
        // holds more, but a merge that does not fit beside it waits for it to end. On a 16 GB card that
        // is the data sets up to about 90 M observations at high multiplicity; the large ones merge
        // their arms one after the other.
        const int32_t all_arm_device = Card(std::min(cards - 1, 2));
        constexpr size_t CARD_BYTES_RESERVED = size_t(3) << 30;
        const bool all_arm = !geometry_prepass && !experiment_.GetGemmiSpaceGroup().has_value()
                             && rsm->GetSearchMinZeta() > 0.0 && cards > 0 && rsm->OnGPU()
                             && (cards >= 3 || 2 * rsm->DeviceBytes() + CARD_BYTES_RESERVED
                                               <= get_gpu_total_memory(all_arm_device));
        // What the merge holds of the card from here on - this engine and the arm's, each on its card - said
        // before the post-refinement is let go: a speculative probe it starts runs beside the merge only where
        // both fit the card (GPUMerge).
        if (p.gpu_merge) {
            const bool arm_beside = all_arm && all_arm_device == rsm->GetGpuDevice();
            const size_t merge_bytes = rsm->OnGPU() ? (arm_beside ? 2 : 1) * rsm->DeviceBytes() : 0;
            logger.Debug("Merge on the GPU: {:.2f} GB", merge_bytes / 1e9);
            p.gpu_merge->Holds(merge_bytes);
            merge_holds_bytes = merge_bytes;
            if (all_arm && !arm_beside)
                merge_on_other_card(all_arm_device, rsm->DeviceBytes());
        }
        release_gather();
        engine_log.ReplayInto(logger);
        rsm->SetLogger(logger);
        // The canonical pass's post-refinement gathers (from the moment the engine has ingested) and fits
        // beside the merges that follow. Where its gather and the selection it ranks would not fit the host
        // budget beside the reflections, this engine and its first merge, it is done before that merge.
        const size_t host_engine = reflection_bytes + rsm->HostIngestBytes();
        const size_t host_merge = rsm->HostMergeBytes();
        constexpr size_t POSTREFINE_RANKED_BYTES = 16;   // PostRefineRotationGeometry's ranking, per partial
        const size_t host_postrefine = n_reflections * (sizeof(PostRefinePartial) + POSTREFINE_RANKED_BYTES);
        bool postrefine_beside = p.postrefine_ahead.valid();
        host_held.Set(host_engine + host_merge + (postrefine_beside ? host_postrefine : 0));
        if (postrefine_beside && host_engine + host_merge + host_postrefine > host_budget_) {
            logger.Info("Host memory: the post-refinement ({:.1f} GB) does not fit beside the merge ({:.1f} GB, "
                        "{:.1f} GB held) within the {:.1f} GB budget - it is done before the merge",
                        host_gb(host_postrefine), host_gb(host_merge), host_gb(host_engine), host_gb(host_budget_));
            p.postrefine_ahead.wait();
            postrefine_beside = false;
        }
        // The cards for the merges made ahead (merges_ahead), decided here from the card count and the cards'
        // totals: card 3 from four cards up, then card 2, the all-observation arm's, whose merge is done when a
        // second one is asked for; on three cards in a live run, which has no quality guard, card 1 and then card
        // 2 where a second engine fits beside the arm's; otherwise the last card - on one card this one - beside
        // the engines it holds, where one more fits its total memory (a live run on two cards has no guard's
        // engine there, which on 16 GB cards is the room for one of the large data sets). And only where one more merge fits
        // the host budget. GPU engines only: on the host it would take the threads the chain runs on. The merge
        // taken is the one this engine would make (see merges_ahead), so where it was made changes only when.
        if (!geometry_prepass && !experiment_.GetGemmiSpaceGroup().has_value() && config_.reference_data.empty()
            && write_output && rsm->OnGPU()) {
            const bool host_fits = host_engine + (all_arm ? 3 : 2) * host_merge
                                   + (postrefine_beside ? host_postrefine : 0) <= host_budget_;
            if (cards >= 4)
                cards_ahead = {Card(3), Card(2)};
            else if (cards == 3 && config_.fast_live) {
                cards_ahead = {Card(1)};
                if ((all_arm ? 2 : 1) * rsm->DeviceBytes() + CARD_BYTES_RESERVED <= get_gpu_total_memory(Card(2)))
                    cards_ahead.push_back(Card(2));
            } else {
                // What the last card holds already: this engine on one card, the all-observation arm's, and the
                // quality guard's where it has card 1 (it merges at most as many observations as this one).
                const int32_t last = Card(cards - 1);
                const int held = (last == rsm->GetGpuDevice() ? 1 : 0) + (all_arm && all_arm_device == last ? 1 : 0)
                                 + (merge_first_part && guard_on_second_gpu && last == Card(1) ? 1 : 0);
                if ((held + 1) * rsm->DeviceBytes() + CARD_BYTES_RESERVED <= get_gpu_total_memory(last))
                    cards_ahead = {last};
            }
            if (!host_fits)
                cards_ahead.clear();
            logger.Debug("Final merge ahead: {}", !host_fits ? "no room on the host" : cards_ahead.empty()
                         ? "no room on a card" : fmt::format("on card {}, {} at most", cards_ahead.front(), cards_ahead.size()));
            // The rocking-width candidates merged ahead (merge_ahead) go where merge_widths puts its copies - the
            // other cards from two up, this one's on one card - counting the engines each card holds from here on:
            // this engine, the all-observation arm's, the quality guard's on card 1 and the merges ahead. The host
            // holds them beside the merges ahead as one engine more each.
            for (int32_t role = cards >= 2 ? 1 : 0; !cards_ahead.empty() && role < cards; ++role) {
                const int32_t card = Card(role);
                const int held = (card == rsm->GetGpuDevice() ? 1 : 0) + (all_arm && all_arm_device == card ? 1 : 0)
                                 + (merge_first_part && guard_on_second_gpu && card == Card(1) ? 1 : 0)
                                 + static_cast<int>(std::count(cards_ahead.begin(), cards_ahead.end(), card));
                rooms_ahead.push_back({card, get_gpu_total_memory(card), held});
            }
            const size_t host_ahead = host_engine + (all_arm ? 3 : 2) * host_merge
                                      + (postrefine_beside ? host_postrefine : 0);
            host_copies_ahead = host_ahead <= host_budget_
                    ? (host_budget_ - host_ahead) / (rsm->HostIngestBytes() + host_merge) : 0;
        }
        if (p.gpu_merge)
            for (const int32_t card : cards_ahead)
                merge_on_other_card(card, rsm->DeviceBytes());
        // The geometry pre-pass decides no group, but a search of a P1 merge of ALL its observations predicts
        // the one the canonical pass will most likely adopt, and that pass merges in it ahead (merges_ahead).
        // All observations, on a copy of the engine, because the pre-pass's own merge is Lorentz-filtered and
        // a screw axis is read on the weak reflections the filter discards: searched on that merge a 4(1)
        // crystal was predicted as its symmorphic group every time. On the last card, beside the rest of the
        // pre-pass and the second pass, under the same card and host rule as a merge ahead; set up as the
        // canonical search is. It decides nothing.
        if (geometry_prepass && !experiment_.GetGemmiSpaceGroup().has_value() && config_.reference_data.empty()
            && rsm->OnGPU() && rsm->GetSearchMinZeta() > 0.0
            && host_engine + 2 * host_merge + (postrefine_beside ? host_postrefine : 0) <= host_budget_
            && (cards >= 4 || 2 * rsm->DeviceBytes() + CARD_BYTES_RESERVED <= get_gpu_total_memory(Card(cards - 1)))) {
            struct Prediction {
                Logger log = Logger::Buffered();
                std::unique_ptr<RotationScaleMerge> rsm;
            };
            auto prediction = std::make_shared<Prediction>();
            prediction->rsm = rsm->CloneIngest(Card(cards - 1), prediction->log);
            prediction->rsm->SetSearchMinZeta(0.0);
            prediction->rsm->SetExportScaledFulls(false);
            prediction->rsm->SetFrenchWilson(false);
            prediction->rsm->IngestDevice(&*rsm);
            SearchSpaceGroupOptions o;
            o.nthreads = static_cast<size_t>(std::max(1, config_.nthreads));
            o.merge_friedel = experiment_.GetScalingSettings().GetMergeFriedel();
            if (end_msg.rotation_lattice_type.has_value()) {
                o.lattice_system = end_msg.rotation_lattice_type->crystal_system;
                o.lattice_centring = end_msg.rotation_lattice_type->centering;
            }
            if (result.consensus_cell.has_value())
                o.cell = gemmi::UnitCell(*result.consensus_cell);
            o.enumerate_all_settings = true;
            o.enumerate_all_rotation_sets = true;
            o.min_primitive_volume_A3 = min_primitive_volume_A3_;
            o.enumerate_non_sohncke = search_non_sohncke_;
            const double d_manual = experiment_.GetScalingSettings().GetHighResolutionLimit_A().value_or(0.0);
            auto group = std::async(std::launch::async, [prediction, o, d_manual]() mutable
                                                        -> std::optional<gemmi::SpaceGroup> {
                pin_gpu(prediction->rsm->GetGpuDevice());
                auto merge = prediction->rsm->Run(/*for_search=*/true, /*full_stats=*/false,
                                                  /*measure_cc_before_corrections=*/false);
                prediction.reset();   // the card is given back before the search
                o.d_min_limit_A = std::max(SearchCut(merge.merged), d_manual);
                o.merge_isa = merge.isa;
                return SearchSpaceGroup(merge.merged, o).best_space_group;
            }).share();
            predicted_groups_.push_back({end_msg.rotation_lattice_type, std::move(group)});
        }
        bool all_arm_beside = false;
        if (all_arm) {
            rsm_all = rsm->CloneIngest(all_arm_device, all_arm_log);
            rsm_all->SetSearchMinZeta(0.0);
            rsm_all->SetExportScaledFulls(false);   // as scale_and_merge sets them for a search merge
            rsm_all->SetFrenchWilson(false);
            // ... and beside this engine's merges only where two merges fit the host budget as well,
            // with the post-refinement where it is still running; otherwise it merges where the search
            // first reads it, after this engine's merges, on its own.
            const size_t host_beside = host_engine + 2 * host_merge + (postrefine_beside ? host_postrefine : 0);
            all_arm_beside = host_beside <= host_budget_;
            if (!all_arm_beside)
                logger.Info("Host memory: two P1 merges side by side need about {:.1f} GB, over the {:.1f} GB "
                            "budget - the all-observation merge is made after this engine's",
                            host_gb(host_beside), host_gb(host_budget_));
        }
        if (rsm_all) {
            // Its observations are copied from this engine's card arrays, not staged from the
            // reflections a second time.
            try {
                rsm_all->IngestDevice(&*rsm);
                if (all_arm_beside)
                    all_arm_ahead = start_all_arm();
            } catch (const JFJochException &e) {
                if (!IsResourceError(e)) throw;
                logger.Warning("Space-group search: the all-observation merge does not fit beside the others ({}); "
                               "it is made in series", e.what());
                rsm_all.reset();
            }
        }
        // The pre-pass's prediction, where it is in: a search still running is one the merge is not waited for.
        // Only the prediction of a pre-pass in this pass's lattice: the beam-centre check's pre-pass at the measured
        // centre predicts too, in its own lattice, and where that is not the one the run went on in (P1 of a
        // triclinic arm beside an I-centred orthorhombic one), its merge ahead was never taken and took a card and
        // the host's threads beside the P1 merges. The latest one in this lattice: a later pre-pass's prediction
        // in another lattice does not replace it.
        std::shared_future<std::optional<gemmi::SpaceGroup>> predicted_group;
        for (const auto &made : predicted_groups_)
            if (made.lattice && end_msg.rotation_lattice_type
                && made.lattice->crystal_system == end_msg.rotation_lattice_type->crystal_system
                && made.lattice->centering == end_msg.rotation_lattice_type->centering)
                predicted_group = made.group;
        if (!cards_ahead.empty() && !predicted_groups_.empty() && !predicted_group.valid())
            logger.Debug("Final merge ahead: no pre-pass prediction was made in this pass's lattice - none used");
        if (!cards_ahead.empty() && predicted_group_for_test_) {
            if (*predicted_group_for_test_)
                merge_ahead(**predicted_group_for_test_);
        } else if (!cards_ahead.empty() && predicted_group.valid()
            && predicted_group.wait_for(std::chrono::seconds(0)) == std::future_status::ready) {
            std::optional<gemmi::SpaceGroup> predicted;
            try {
                predicted = predicted_group.get();
            } catch (const std::exception &e) {
                logger.Debug("Final merge ahead: the pre-pass search failed ({})", e.what());
            }
            logger.Debug("Final merge ahead: the pre-pass predicts {}", predicted ? predicted->xhm() : "no group");
            if (predicted)
                merge_ahead(*predicted);
        }
    }

    // The geometry pre-pass reads the per-image reflections exactly twice more: they were just
    // ingested above, and the post-refinement at the end of the pass reads a narrow
    // (hkl, frame, I, sigma, observed position) view of them. Nothing else in the pre-pass
    // touches them - its reflections are never written, and the scaling engine reads back only
    // per-frame fields - so take the post-refine's view NOW and hand each image's vector back as
    // it is read: on a fine-sliced long axis the vectors are gigabytes, held to the end of the
    // pass for those 32 bytes a partial. A run with a reference MTZ keeps them: resolving the
    // indexing ambiguity re-reads them (and re-ingests). So does an engine that scales on the host,
    // which reads them in its merges (RotationScaleMerge::ReadsReflections): there the view is taken
    // once the engine is done with them (prepare_post_refine).
    if (geometry_prepass && rsm && config_.reference_data.empty() && !rsm->ReadsReflections())
        prepass_postrefine_obs = GatherPostRefineObservations(
                indexer->GetIntegrationOutcome(), config_.nthreads,
                /*release_reflections=*/true, logger);

    // What a rotation merge leaves in the result, taken in the order the merges are made - which, for
    // the all-observation arm merged beside the others, is where the search reads it.
    const auto take_merge = [&](const std::string &label, bool for_search, RotationScaleMerge::Result r)
            -> ScaleMergeResult {
        RecordRotationMerge(label, for_search, r, result, logger);
        Note(fmt::format("merge in {}: {} unique", label, r.merged.size()));
        return ScaleMergeResult{std::move(r.merged), std::move(r.statistics),
                                r.cc_half_before_corrections,
                                std::move(r.reference_statistics), r.reference_isa,
                                std::move(r.scaled_fulls)};
    };

    // measure_cc: whether anything reads the result's cc_half_before_corrections, which costs a
    // merge of its own - only the first merge, which the two-pass quality guard reads.
    auto scale_and_merge = [&](const std::string &label, bool for_search, bool measure_cc = false,
                               bool export_fulls = false) -> ScaleMergeResult {
        TimingMark mark(logger, "merge " + label);
        if (rsm) {
            phase("Scale/combine/merge (" + label + ")");
            // A merge after the widths were decided at the adopted group is made as before them, with the single
            // width, and the widths are decided again on the merge the run ends with (below).
            if (widths_merged && !for_search) {
                rsm->UseRockingWidth(0);
                rocking_width_choice = 0;
                widths_merged = false;
            }
            // The geometry pre-pass merges only to choose the space group and to give the quality
            // guard something to judge the second pass against; its reflections are never written,
            // so the parts of the merge that only fill in an output file are skipped there.
            // Only a merge that may be written hands its fulls back: they are a copy as long as the
            // fulls, and the search merges and the pre-pass never write a .hkl.
            rsm->SetExportScaledFulls(export_fulls
                                      || (!for_search && !geometry_prepass && write_output && config_.write_merged));
            rsm->SetExportScaledFullsUncut(config_.sweep_member);
            // Amplitudes are made once, on the merge that is written, where the anisotropy tensor
            // their prior uses is known (see below) - not on every merge the tail makes on its way.
            rsm->SetFrenchWilson(false);
            return take_merge(label, for_search,
                              rsm->Run(for_search, /*full_stats=*/!geometry_prepass,
                                       /*measure_cc_before_corrections=*/measure_cc));
        }
        // Stills (rotation goes through RotationScaleMerge above).
        const bool verdicts = config_.export_observations && !for_search && write_output;
        auto sm = StillsScaleMerge(experiment_, indexer->GetIntegrationOutcome(), result.consensus_cell,
                                   stills_run_width_, config_.reference_data, for_search, verdicts, config_.nthreads,
                                   logger, [&](const std::string &name) { phase(name + " (" + label + ")"); },
                                   stills_spill_);
        if (!for_search) {
            stills_error_model_ = sm.error_model;
        }
        if (verdicts) {
            observation_verdicts_ = std::make_shared<const ObservationVerdicts>(std::move(sm.verdicts));
            observation_d_min_ = sm.d_min;
            observation_run_width_ = sm.used_width;
        }
        // The curve the frames were predicted through, which --mode scale passes in again: the one the
        // post-refinement used is balanced against this run's merge, and balancing it again would move it.
        end_msg.stills_run_width = stills_run_width_;
        if (sm.resolution_fit_A)
            result.resolution_fit_A = sm.resolution_fit_A;
        result.error_model_isa = sm.isa;
        result.error_model_isa_resolved = sm.isa_resolved;
        result.error_model_a = sm.a;
        result.error_model_b = sm.b;
        result.error_model_c = sm.c;
        ScaleMergeResult out;
        out.merged = std::move(sm.merged);
        out.statistics = std::move(sm.statistics);
        out.reference_statistics = std::move(sm.reference_statistics);
        out.cc_half_before_corrections = out.statistics.overall.cc_half_internal;   // no surfaces on this path
        logger.Info("Merge complete ({} unique reflections, {})", out.merged.size(), label);
        Note(fmt::format("merge in {}: {} unique", label, out.merged.size()));
        return out;
    };

    // First pass: P1 when searching, or directly the user-fixed space group. A guard merging beside it
    // (above) may still be reading the outcomes, so this merge holds its write-back until it has.
    const bool guard_beside = merge_first_part && guard_ahead.valid();
    if (guard_beside)
        rsm->SetWriteBackPerFrameScale(false);
    // Stills: a crystal indexed in a lattice that contains the run's - an axis multiple, or the run's in
    // another setting - is put on the run's cell before anything is scaled, rather than left out.
    if (!rsm && result.consensus_cell) {
        const auto relabel = RelabelOnSublattice(indexer->GetIntegrationOutcome(), *result.consensus_cell,
                                                 experiment_.GetIndexingSettings(), config_.nthreads);
        logger.Info("Put {} crystal(s) indexed in a lattice containing the run's on the run's cell: {} "
                    "reflections at its nodes kept (mean I/sigma {:.2f}), {} between them dropped ({:.2f})",
                    relabel.frames, relabel.reflections_kept, relabel.kept_i_sigma, relabel.reflections_dropped,
                    relabel.dropped_i_sigma);
    }
    const auto initial_sg = experiment_.GetGemmiSpaceGroup();
    // Stills in a group whose lattice admits alternative indexings: each crystal was indexed in one of
    // them at random. They are made consistent before anything is scaled, from their intensities against
    // each other, against a reference where one is given (which then also fixes the indexing the merge is
    // written in; IndexAndRefine::ScaleImage put each image into its best indexing against it already) and
    // from their own cells.
    if (!rsm && initial_sg && result.consensus_cell) {
        const auto ops = ReindexAmbiguityOperators(*result.consensus_cell, *initial_sg);
        if (!ops.empty()) {
            const auto t0 = std::chrono::steady_clock::now();
            const auto rf = ResolveIndexingAmbiguity(indexer->GetIntegrationOutcome(), experiment_,
                                                     *result.consensus_cell, ops, config_.reference_data,
                                                     config_.nthreads, stills_spill_);
            result.ambiguity_time_s = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
            LogCellMetric(logger, rf.model.metric, ops, rf.metric_log_odds);
            result.ambiguity_reference_free = true;
            result.ambiguity_reference_free_applied = !ambiguity_reference;
            result.ambiguity_crystals = rf.crystals;
            result.ambiguity_reindexed = ambiguity_reference ? rf.reference_overruled : rf.reindexed;
            result.ambiguity_separation_sigma = rf.median_sigma;
            result.ambiguity_decided_fraction = rf.decided_fraction;
            logger.Info("Indexing ambiguity resolved {}: {} of {} crystals reindexed; median separation {:.1f} "
                        "sigma, {:.0f}% of crystals decided at over 3 sigma (CC with the rest {:.3f} as chosen, "
                        "{:.3f} otherwise); {} crystal(s) where the cell outweighed the intensities; {} sweeps, "
                        "{:.2f} s", ambiguity_reference ? "against the reference and from the data" : "from the data",
                        rf.reindexed, rf.crystals, rf.median_sigma, 100.0 * rf.decided_fraction, rf.cc_chosen,
                        rf.cc_other, rf.cell_moved, rf.sweeps, result.ambiguity_time_s);
            if (ambiguity_reference)
                logger.Info("Indexing ambiguity: {} of {} crystals put by the data and their cells into another "
                            "indexing than the reference alone would", rf.reference_overruled, rf.crystals);
            Note(fmt::format("indexing ambiguity: {} of {} crystals reindexed", rf.reindexed, rf.crystals));
            ambiguity_reference = true;
        }
    }
    // The rocking width, decided at the resolution d_limit; the merge that wins, empty where the single width's
    // merge could not be made. takes_out: the single width's merge is the first answer merge in this group
    // (RotationScaleMerge::Run takes stretches out of the data and decides the stretch hypothesis there).
    // ahead: the widths' merges made ahead in this group at d_limit, each by its engine (merge_ahead), which are
    // the ones made here would be: they are read instead.
    // The rocking width, decided late. Every merge so far - the space-group search, the screw axes, the
    // supercell and twin tests - divided by the single width, the model every one of those decisions was
    // made with; the widths that grow with d (RockingWidthFit.h) are carried by the engine as hypotheses.
    // Here the group is known, and the answer's merge is made with each width, at the resolution the answer
    // was cut at and with its scaled fulls; a width replaces the one before it only where the data's own
    // agreement says it is the better merge (CompareMergeAgreement), never on how well it fits the rocking
    // curves' shape. A width the merge cannot be made with (no rocking event whole enough) is out. The answer
    // is the merge that wins, the single width's where no other does. A sweep of several hands its fulls to the joint merge,
    // which decides its own group, screws and joining on them: they stay the single width's, as every decision
    // of the sweep's own was.
    struct WidthsAhead {
        std::vector<std::optional<RotationScaleMerge::Result>> merge;   // by width
        std::vector<std::unique_ptr<RotationScaleMerge>> engine;        // the engine that made each
    };
    const auto merge_widths = [&](double d_limit, bool takes_out, WidthsAhead *ahead = nullptr)
            -> std::optional<ScaleMergeResult> {
        std::optional<ScaleMergeResult> out;
        TimingMark mark(logger, "rocking width hypotheses");
        phase("Merging with the resolution-dependent rocking widths");
        const gemmi::SpaceGroup group = *experiment_.GetGemmiSpaceGroup();
        const auto widths = rsm->RockingWidths();
        const auto manual_d_min = experiment_.GetScalingSettings().GetHighResolutionLimit_A();
        rsm->SetWriteBackPerFrameScale(false);
        rsm->SetExportScaledFulls(true);
        rsm->SetExportScaledFullsUncut(false);
        rsm->SetFrenchWilson(false);
        rsm->SetDMinLimit(d_limit);
        const auto candidate = [&](int w) { return RockingWidthCandidate(widths, w); };
        // No merge depends on the merges made before it (RotationScaleMerge::RunArm), so the candidates are
        // merged on copies of the engine beside the single width's merge on this one: one copy for each where
        // the cards and the host hold them all, otherwise one for all of them. A width's merge divides by the same
        // numbers on any engine and after any other width (UseRockingWidth), and on cards of one model on any
        // card, so where it is made changes only how long the widths take, and the loop takes the merges as they
        // come in. GPU engines only, as the merges made ahead. From two cards up the copies go on the other cards,
        // each on the one holding the fewest engines of this run (RockingWidthCopyCards) - a merge made ahead and
        // not taken still holds its card - where one more fits the card's total, as a merge ahead does. With one
        // card, or where no other card has room, they go beside this engine, and the card holds them as the
        // merges said they would, or, where that is more, once the work let in beside the merges on what they
        // said has ended - waited for, so that the choice is the same every time.
        struct Candidate {
            int w;
            std::promise<std::optional<RotationScaleMerge::Result>> merge;
            Logger log = Logger::Buffered();
        };
        std::vector<Candidate> candidates;
        for (int w = 1; w < static_cast<int>(widths.size()); ++w)
            if (candidate(w))
                candidates.push_back({w, {}});
        constexpr size_t CARD_BYTES_RESERVED = size_t(3) << 30;
        const size_t host_postrefine = p.postrefine_ahead.valid() ? n_reflections * (sizeof(PostRefinePartial) + 16) : 0;
        const size_t host_engine = rsm->HostIngestBytes() + rsm->HostMergeBytes();
        const auto engines_on = [&](int32_t card) {
            int n = 0;
            for (const MergeAhead &m : merges_ahead) {
                n += m.rsm && m.rsm->GetGpuDevice() == card ? 1 : 0;
                for (const auto &c : m.width_copies)
                    n += c->GetGpuDevice() == card ? 1 : 0;
            }
            return n;
        };
        std::vector<int32_t> copy_cards;   // the card of each copy
        std::deque<GPUMerge> copies_on_other_cards;
        if (const int32_t cards = get_gpu_count(); !ahead && rsm->OnGPU() && cards >= 2) {
            size_t host_copies = 0;
            while (host_copies < candidates.size()
                   && reflection_bytes + (2 + host_copies) * host_engine + host_postrefine <= host_budget_)
                ++host_copies;
            std::vector<CardRoom> rooms;
            for (int32_t role = 1; role < cards; ++role)
                rooms.push_back({Card(role), get_gpu_total_memory(Card(role)), engines_on(Card(role))});
            copy_cards = RockingWidthCopyCards(rooms, host_copies, rsm->DeviceBytes(), CARD_BYTES_RESERVED);
            if (p.gpu_merge)
                for (const int32_t card : copy_cards)
                    copies_on_other_cards.emplace_back(card).Holds(rsm->DeviceBytes());
        }
        int n_beside = static_cast<int>(copy_cards.size());
        bool holds_more = false;
        const size_t ahead_here = engines_on(rsm->GetGpuDevice()) * rsm->DeviceBytes();
        for (int n = static_cast<int>(candidates.size()); !ahead && rsm->OnGPU() && n > 0 && n_beside == 0; --n) {
            const size_t card = (1 + n) * rsm->DeviceBytes();
            if (card + ahead_here + CARD_BYTES_RESERVED > get_gpu_total_memory(rsm->GetGpuDevice())
                || reflection_bytes + (1 + n) * host_engine + host_postrefine > host_budget_)
                continue;
            if (card <= merge_holds_bytes)
                n_beside = n;
            else if (p.gpu_merge) {
                p.gpu_merge->Holds(card);
                std::optional<TimingMark> beside_mark(std::in_place, logger, "rocking width: GPU work beside wait");
                const bool room = wait_for_gpu_work_beside(std::chrono::minutes(10));
                beside_mark.reset();
                if (!room) {
                    p.gpu_merge->Holds(merge_holds_bytes);
                    break;
                }
                n_beside = n;
                holds_more = true;
            }
        }
        if (!ahead && rsm->OnGPU() && static_cast<size_t>(n_beside) < candidates.size())
            logger.Debug("Rocking width: {} of {} candidates without a copy of the engine - no room on the cards or "
                         "the host", candidates.size() - n_beside, candidates.size());
        if (copy_cards.empty())
            copy_cards.assign(n_beside, rsm->GetGpuDevice());
        if (n_beside > 0) {
            std::string on_cards;
            for (const int32_t card : copy_cards)
                on_cards += (on_cards.empty() ? "" : ", ") + std::to_string(card);
            logger.Debug("Rocking width: {} candidates, {} copies of the engine on cards {}", candidates.size(),
                         n_beside, on_cards);
        }
        std::vector<std::unique_ptr<RotationScaleMerge>> beside;
        std::vector<std::future<void>> beside_done;
        if (n_beside > 0)
            host_held.Set(reflection_bytes + (1 + n_beside) * host_engine + host_postrefine);
        for (int e = 0; e < n_beside; ++e) {
            Logger ingest_log = Logger::Buffered();
            beside.push_back(rsm->CloneIngest(copy_cards[e], ingest_log));
            try {
                beside.back()->IngestDevice(&*rsm);
            } catch (const JFJochException &ex) {
                if (!IsResourceError(ex)) throw;
                logger.Warning("Rocking width: a copy of the engine did not fit beside the others ({}); {} merged beside "
                               "this one", ex.what(), e);
                beside.pop_back();
                n_beside = e;
                break;
            }
            ingest_log.ReplayInto(logger);
            beside.back()->SetLogger(logger);
        }
        const auto width_text = [&widths](int w) {
            return fmt::format("Rocking width ({:.3f} sigma_M)^2 + ({:.2e} 1/A x d)^2", widths[w].kappa,
                               widths[w].rlp_sigma_recipA);
        };
        // Copy e merges candidate e, the last copy the rest.
        const auto copy_of = [&](size_t k) { return std::min(static_cast<int>(k), n_beside - 1); };
        for (int e = 0; e < n_beside; ++e)
            beside_done.push_back(std::async(std::launch::async, [&, e] {
                RotationScaleMerge &copy = *beside[e];
                pin_gpu(copy.GetGpuDevice());
                for (size_t k = e; k < candidates.size() && copy_of(k) == e; ++k) {
                    Candidate &c = candidates[k];
                    copy.UseRockingWidth(c.w);
                    copy.SetLogger(c.log);
                    try {
                        c.merge.set_value(copy.Run(/*for_search=*/false, /*full_stats=*/true,
                                                   /*measure_cc_before_corrections=*/false, &group));
                    } catch (const JFJochException &ex) {
                        if (IsResourceError(ex)) {
                            c.merge.set_exception(std::current_exception());   // made again in series (merge_with)
                        } else {
                            c.log.Info("{}: no merge ({})", width_text(c.w), ex.what());
                            c.merge.set_value(std::nullopt);
                        }
                    } catch (...) {
                        c.merge.set_exception(std::current_exception());
                    }
                    copy.SetLogger(logger);
                }
            }));
        // The engine whose merges the loop reads - the copy for a candidate where there is one.
        RotationScaleMerge *in_use = &*rsm;
        const auto wait_beside = [&] { for (auto &f : beside_done) f.wait(); };
        bool took_out = false;   // see below
        const auto merge_with = [&](int w) -> std::optional<RotationScaleMerge::Result> {
            if (ahead) {
                in_use = ahead->engine[w].get();
                return std::move(ahead->merge[w]);
            }
            if (n_beside > 0 && w > 0 && !took_out) {
                const size_t k = std::find_if(candidates.begin(), candidates.end(),
                                              [w](const Candidate &x) { return x.w == w; }) - candidates.begin();
                Candidate &c = candidates[k];
                try {
                    auto merge = c.merge.get_future().get();
                    c.log.ReplayInto(logger);
                    in_use = beside[copy_of(k)].get();
                    return merge;
                } catch (const std::exception &e) {
                    if (!IsResourceError(e)) throw;
                    logger.Warning("{}: its merge beside the others ran out of resources and is made again in series "
                                   "({})", width_text(w), e.what());
                }
                // On this engine, once the copies are done.
                wait_beside();
                if (n_beside == static_cast<int>(candidates.size()))
                    beside[k].reset();   // a copy of this candidate's own: what it holds of the card goes back
                in_use = &*rsm;
            }
            rsm->UseRockingWidth(w);
            for (const bool alone : {n_beside == 0, true}) {
                try {
                    return rsm->Run(/*for_search=*/false, /*full_stats=*/true, /*measure_cc_before_corrections=*/false,
                                    takes_out && w == 0 ? nullptr : &group);
                } catch (const JFJochException &e) {
                    if (!IsResourceError(e)) {
                        logger.Info("{}: no merge ({})", width_text(w), e.what());
                        break;
                    }
                    logger.Warning("{}: {} ({})", width_text(w), alone ? "not tested, its merge ran out of resources"
                                   : "its merge beside the others ran out of resources and is made again in series",
                                   e.what());
                    if (alone)
                        break;
                    wait_beside();
                }
            }
            return std::nullopt;
        };
        int best = 0;
        const bool taken_out_before = !rsm->GetTakenOut().frames.empty();
        std::optional<RotationScaleMerge::Result> best_merge = merge_with(0);
        if (takes_out && !taken_out_before && !rsm->GetTakenOut().frames.empty() && n_beside > 0) {
            // The single width's merge took stretches out of the data (RotationScaleMerge::TakenOut), which the
            // copies merged beside it still hold: the other widths are made again on this engine.
            logger.Info("Rocking width: the single width's merge took stretches out of the data - the other "
                        "widths are merged again without them");
            wait_beside();
            took_out = true;
        }
        RotationScaleMerge *best_engine = in_use;   // the engine that made best_merge
        // In series the one engine goes on to the other widths, so the per-frame scales of the best merge are
        // kept with it: written back from here, it is the answer's merge without being made again.
        std::optional<RotationScaleMerge::PerFrameScale> best_scales;
        if (!ahead && n_beside == 0 && best_merge)
            best_scales = rsm->LastPerFrameScale();
        for (int w = 1; best_merge && w < static_cast<int>(widths.size()); ++w) {
            if (!candidate(w))
                continue;
            auto merge = merge_with(w);
            if (!merge)
                continue;
            const auto c = CompareMergeAgreement(best_merge->merged, best_merge->scaled_fulls, merge->merged,
                                                 merge->scaled_fulls, group, config_.nthreads);
            logger.Info("Rocking width ({:.3f} sigma_M)^2 + ({:.2e} 1/A x d)^2 against ({:.3f} sigma_M)^2 + ({:.2e} "
                        "1/A x d)^2: {} - {}", widths[w].kappa, widths[w].rlp_sigma_recipA, widths[best].kappa,
                        widths[best].rlp_sigma_recipA, c.prefer_b ? "adopted" : "not adopted", c.reason);
            if (c.prefer_b) {
                best = w;
                best_merge = std::move(merge);
                best_engine = in_use;
                if (best_scales)
                    best_scales = rsm->LastPerFrameScale();
            }
        }
        for (auto &f : beside_done)
            f.get();
        // Whether the winner was the last merge its engine made.
        const bool best_is_last = best_engine->RockingWidthInUse() == best;
        rocking_width_choice = best;
        // The answer is the merge the widths were judged against, the single width's among them: that merge is
        // made at the answer's resolution, and what it decides about the sweep's frames - which stretches the
        // per-image channels flag, and which of them it removes - is not always what the answer's own merge
        // decided over the whole range. Measured on two weak sweeps with ice and powder rings: the single width's
        // merge here removed the weak stretches whole and read better than every other width, while the answer,
        // made before, had kept them (R_meas 4.1 and 9.9 against 0.35 and 1.6 without them).
        if (best_merge && (best_scales || best_is_last)) {
            // The winner's per-frame scales are held, or it was the last merge its engine made, on the
            // partialities that engine still holds: it is the answer's merge, which only writes its per-frame
            // scales back and keeps the unmerged reflections where they are written.
            if (best_scales)
                rsm->WriteBackPerFrameScale(*best_scales);
            else
                best_engine->WriteBackPerFrameScale();
            if (!(write_output && config_.write_merged))
                RotationScaleMerge::Free(best_merge->scaled_fulls);
            out = take_merge(group.short_name() + ", rocking width", false, std::move(*best_merge));
        } else if (best_merge) {
            // Made again as the answer's merge is: its per-frame scales and the unmerged reflections it writes.
            best_engine->UseRockingWidth(best);
            best_engine->SetWriteBackPerFrameScale(true);
            best_engine->SetExportScaledFulls(write_output && config_.write_merged);
            out = take_merge(group.short_name() + ", rocking width", false,
                             best_engine->Run(/*for_search=*/false, /*full_stats=*/true,
                                        /*measure_cc_before_corrections=*/false, &group));
        }
        rsm->UseRockingWidth(best);
        if (ahead)
            rsm->TakeScalePartialsChoice(*ahead->engine[0]);   // as the single width's merge here would have made it
        if (best > 0)
            rsm->SetExportScaledFulls(write_output && config_.write_merged);
        if (n_beside > 0) {
            beside.clear();
            host_held.Set(reflection_bytes + host_engine + host_postrefine);
        }
        if (holds_more)
            p.gpu_merge->Holds(merge_holds_bytes);
        rsm->SetDMinLimit(manual_d_min);
        rsm->SetWriteBackPerFrameScale(true);
        Note(fmt::format("rocking width: ({:.3f} sigma_M)^2 + ({:.2e} 1/A x d)^2", widths[best].kappa,
                         widths[best].rlp_sigma_recipA));
        return out;
    };

    auto sm = scale_and_merge(initial_sg ? initial_sg->short_name() : "P1", !initial_sg.has_value(),
                              /*measure_cc=*/true);
    if (guard_beside) {
        guard_ingested.get_future().wait();
        rsm->WriteBackPerFrameScale();
        rsm->SetWriteBackPerFrameScale(true);
    }

    // The two-pass quality guard judges the second pass against the first on THIS merge, which both
    // passes make in the same terms - P1 (or the group the user fixed), full range, no correction
    // surfaces - where their final merges need not even be in the same group. See RunAllPasses. Where
    // the pre-pass integrated only part of the sweep, it is the same merge of those frames (above);
    // a guard merging beside the chain is read where the pass first needs it (below).
    const auto record_search_merge = [&](const ScaleMergeResult &counted, ProcessResult &into) {
        const auto &o = counted.statistics.overall;
        into.search_merge_completeness_measured = o.possible_unique_reflections > 0;
        into.search_merge_completeness = into.search_merge_completeness_measured
                ? 100.0 * o.unique_reflections / o.possible_unique_reflections : 0.0;
        into.search_merge_cc_half = counted.cc_half_before_corrections;
        if (!counted.statistics.shells.empty()) {
            into.search_merge_inner_cc_half = counted.statistics.shells.front().cc_half_internal;
            into.search_merge_inner_reflections = counted.statistics.shells.front().unique_reflections;
        }
        // ... and the reflections it holds on the principal axial rows, which the guard needs
        // separately because CC1/2 cannot express them (see RunAllPasses). Only the low-order
        // part is counted: a screw is read off the strong start of its row - the evidence gate
        // wants four absences in one zone, and on a 70 A axis that is already at 7 A - while the
        // high-order axial reflections are as numerous as they are uninformative and would dilute
        // exactly the difference this number exists to show.
        //
        // Both counts are taken over the reflections this pass's own lattice centring allows, and
        // that is what makes them the same measurement on the two sides. Each pass merges on its
        // OWN conventional cell, so a pass that finds a centring the other did not carries the
        // centring-extinguished half (two thirds, R; three quarters, F) of that cell's reflections
        // as measured noise: measured, two crystals compare merges holding 2.0x the reflections of
        // the other, with different axial rows, for no reason but the setting. What both settings
        // describe is the primitive lattice, and these are its reflections.
        const auto centring_allows = [c = result.consensus_centering.value_or('P')]
                (const MergedReflection &r) {
            switch (c) {   // rhombohedral is described obverse everywhere in this code
                case 'A': return (r.k + r.l) % 2 == 0;
                case 'B': return (r.h + r.l) % 2 == 0;
                case 'C': return (r.h + r.k) % 2 == 0;
                case 'I': return (r.h + r.k + r.l) % 2 == 0;
                case 'F': return (r.h + r.k) % 2 == 0 && (r.h + r.l) % 2 == 0;
                case 'R': return (-r.h + r.k + r.l) % 3 == 0;
                default: return true;
            }
        };
        constexpr float AXIAL_ROW_LOW_ORDER_D_A = 4.0f;
        // A hexagonal lattice has three principal rows normal to c, a*, b* and a* - b*, related by its six-fold:
        // which two of them are the axes is the indexing's choice, and two passes can choose differently - and
        // then count different rows (measured: a header pass held 11 reflections on its h00 row; the refined
        // pass held the same row as 10 on h-h0, and its own h00 row - one whose reflections cross the sphere at
        // |zeta| 0.6, which the search merge leaves out - not at all, and it was sent back for losing the row).
        // On such a lattice the third row is counted as well.
        const bool hexagonal = result.consensus_cell && std::fabs(result.consensus_cell->gamma - 120.0f) < 1.0f
                               && std::fabs(result.consensus_cell->a - result.consensus_cell->b)
                                  < 0.01f * result.consensus_cell->a;
        into.search_merge_axial_reflections = std::count_if(
                counted.merged.begin(), counted.merged.end(), [&](const MergedReflection &r) {
                    const bool axial = ((r.h == 0) + (r.k == 0) + (r.l == 0)) == 2
                                       || (hexagonal && r.l == 0 && r.h == -r.k);
                    return axial && r.d > AXIAL_ROW_LOW_ORDER_D_A && centring_allows(r);
                });
        // The signal the pass measured, and the size of the merge it measured it in, which is
        // what the guard decides on.
        constexpr float STRONG_I_OVER_SIGMA = 2.0f;
        into.search_merge_strong_reflections = std::count_if(
                counted.merged.begin(), counted.merged.end(), [&](const MergedReflection &r) {
                    return r.sigma > 0 && r.I / r.sigma >= STRONG_I_OVER_SIGMA && centring_allows(r);
                });
        into.search_merge_negative_reflections = std::count_if(
                counted.merged.begin(), counted.merged.end(), [&](const MergedReflection &r) {
                    return r.sigma > 0 && r.I / r.sigma <= -STRONG_I_OVER_SIGMA && centring_allows(r);
                });
        into.search_merge_reflections = std::count_if(counted.merged.begin(), counted.merged.end(),
                                                        centring_allows);
        into.search_merge_off_ice = {};
        for (const MergedReflection &r : counted.merged)
            if (centring_allows(r) && !IsOnIceRing(r.d, config_.spot_finding.ice_ring_width_Q_recipA)) {
                into.search_merge_off_ice[0] += r.sigma > 0 && r.I / r.sigma >= STRONG_I_OVER_SIGMA;
                into.search_merge_off_ice[1] += r.sigma > 0 && r.I / r.sigma <= -STRONG_I_OVER_SIGMA;
                ++into.search_merge_off_ice[2];
            }
    };
    if (!guard_beside)
        record_search_merge(guard_merge ? *guard_merge : sm, result);
    if (subset_merge) {
        ProcessResult subset_view;
        record_search_merge(*subset_merge, subset_view);
        result.prepass_subset_merge = SearchSignal(subset_view);
    }

    // Rotation two-pass geometry pre-pass: this first scale/merge has now fitted a frame-order-smoothed
    // mosaicity and written it back onto the per-frame outcomes. Capture it for the second pass's Bragg
    // prediction (so prediction uses the smoothed value, not a fresh per-image estimate) and post-refine +
    // apply the detector geometry from this integration. That is all the pre-pass is for: everything
    // the second pass consumes from it is fitted here, and the space group is left to the second pass
    // (see the search gate below).
    // postrefine_probe_ brings the post-refinement into a CANONICAL pass as well, where the
    // pre-pass moved the geometry: the fit it committed was made on reflections integrated at the
    // geometry BEFORE the move, and whether it has finished walking can only be asked of
    // reflections integrated at the geometry after it. The probe measures - it applies nothing and
    // leaves the smoothed mosaicity and the pre-pass lattice alone, which stay pass 1's for every
    // pass that consumes them; RunAllPasses decides what to do with the answer.
    if (geometry_prepass && rsm && experiment_.IsRotationIndexing())
        post_refine_geometry();

    // Live, the molecular replacement of a prediction (or of --mr) starts here, on this pass's merge, and runs
    // beside the second pass on a card of its own where there is one, with a quarter of the threads. It is a
    // hypothesis: the answer's merge takes its placement over only where it holds there (CarryMolecularReplacement)
    // and searches itself otherwise. Its group is a quick one of its own, from this merge's search to the
    // resolution the placements are scored at - the pre-pass decides no group for the run - so the merge searched is
    // this one averaged into that group, on the axes the answer's files would be written on.
    if (geometry_prepass && config_.fast_live && config_.model && result.consensus_cell
        && config_.reference_data.empty() && (config_.force_mr || PrepareSearchModel(*config_.model).predicted)) {
        early_mr_ = std::make_shared<EarlyMolecularReplacement>();
        early_mr_->run = std::async(std::launch::async,
                [early = early_mr_.get(), p1 = sm.merged, cell = *result.consensus_cell, fixed_sg = initial_sg,
                 lattice = end_msg.rotation_lattice_type, isa = result.error_model_isa, model = config_.model,
                 rfree_fraction = experiment_.GetScalingSettings().GetRfreeFraction(),
                 nthreads = static_cast<size_t>(std::max(1, config_.nthreads / 4)), card = Card(1)]() mutable {
            GPUWorkBeside beside;
            if (get_gpu_count() > 0)
                pin_gpu(card);
            gemmi::SpaceGroup sg;
            if (fixed_sg) {
                sg = *fixed_sg;
            } else {
                SearchSpaceGroupOptions o;
                o.nthreads = nthreads;
                o.merge_friedel = true;
                o.d_min_limit_A = 3.0;
                if (lattice) {
                    o.lattice_system = lattice->crystal_system;
                    o.lattice_centring = lattice->centering;
                }
                o.cell = gemmi::UnitCell(cell);
                o.enumerate_all_settings = true;
                o.enumerate_all_rotation_sets = true;
                o.merge_isa = isa;
                const SearchSpaceGroupResult found = SearchSpaceGroup(p1, o);
                if (found.best_space_group)
                    sg = *found.best_space_group;
                else if (found.point_group_representative)
                    sg = *found.point_group_representative;
                else {
                    MolecularReplacementResult none;
                    none.failure_reason = "no space group from the pre-pass merge";
                    return none;
                }
            }
            const gemmi::Op cob = ChooseOutputSetting(cell, sg);
            if (const gemmi::SpaceGroup *moved = SpaceGroupInBasis(sg, cob);
                    !(cob == gemmi::Op::identity()) && moved != nullptr) {
                p1 = ReindexReflections(p1, HklOperator(cob));
                cell = CellInBasis(cell, cob);
                sg = *moved;
            }
            early->merged = AverageIntoGroup(p1, sg, cell);
            early->cell = cell;
            early->space_group = sg;
            AssignRfreeFlags(early->merged, sg, rfree_fraction, 500, cell, nthreads);
            FrenchWilsonOptions fw_opts;
            fw_opts.num_threads = nthreads;
            fw_opts.anisotropy_hkl = AnisotropyPriorHKL(early->merged, gemmi::UnitCell(cell), &sg);
            ApplyFrenchWilson(early->merged, sg, fw_opts);
            early->log.Info("Molecular replacement on the geometry pre-pass's merge, in {} from its own search, beside "
                            "the second pass", sg.xhm());
            return RunMolecularReplacement(*model, {{"geometry pre-pass's merge", &early->merged, cell, sg}},
                                           early->log, nthreads);
        });
    }

    // For a de-novo search, gate the P1 scaling+merge (the pass that feeds the space-group search) at
    // <I/sigma> >= 1 over thin resolution shells: noise-dominated high-res shells otherwise mislead
    // the determination, where a single artifact (a zinger the box sum integrates whole, or a
    // weak-reflection profile-fit runaway) has an astronomical resolution-normalised E and wrecks the
    // intensity-correlation / second-moment statistics. The final in-symmetry merge keeps the full
    // range (only this P1 search pass is cut); a manual --scaling-high-resolution, if coarser, wins.
    // The geometry pre-pass does not determine the space group. Its integration is at the header
    // geometry, which is the thing the second pass exists to improve on, and the symmetry evidence
    // moves with the geometry: measured on a rotation crystal, 0.33 mm of distance and 0.65 px of
    // beam centre took the screw-axis evidence from -19 to +311 nats, where merging the same
    // integration in symmetry instead of P1 moved it 2.5. Deciding on the worse integration also
    // fails in one direction only - every statistic the search weighs is a ratio of the candidate
    // merge's scatter to the subgroup's, so poorly-integrated data inflate them and REFUSE real
    // symmetry (corpus-wide the misses run ten under-calls to one over-call). So the search runs on
    // the canonical pass, at the refined geometry, and the pre-pass skips it along with the
    // in-symmetry re-merge that only exists to serve it.
    const bool search_space_group = !geometry_prepass && !initial_sg.has_value();

    double d_min_search = 0.0;
    if (search_space_group) {
        d_min_search = SearchCut(sm.merged);
        const double d_manual = experiment_.GetScalingSettings().GetHighResolutionLimit_A().value_or(0.0);
        if (rsm && d_min_search > d_manual) {
            logger.Info("Space-group search: re-scaling the P1 pass at {:.2f} A (<I/sigma> >= 1)", d_min_search);
            rsm->SetDMinLimit(d_min_search);
            sm = scale_and_merge("P1, space-group search", true);
            rsm->SetDMinLimit(d_manual > 0.0 ? std::optional<double>(d_manual) : std::nullopt);
        }
    }

    std::ostringstream stats_text;
    // The indexing-ambiguity paragraph as it went into stats_text, so that a model which then
    // settles the ambiguity can withdraw it; empty where there was none.
    std::string ambiguity_warning_text;
    // True when the point group below was chosen BY THE SEARCH (rather than given by the user) and is
    // above triclinic - i.e. a promotion was made, which is what makes a later "the Laue class is
    // holohedral so there is no twin law" conclusion circular.
    bool promoted_point_group = false;
    // The twin-law merge (<prefix>_twin_<SG>): where the adopted group may have absorbed a twin law,
    // the subgroup a second merge is made in and the law it carries, in the scaler's frame, and why.
    // The decisions below that name a subgroup leave it here: the group a refused promotion was
    // adopted over (a twin gate overruled), and the indexed lattice's group a metric re-ask promoted
    // from. Report and an extra file only - nothing the run writes as its answer reads any of it.
    std::optional<gemmi::SpaceGroup> twin_overruled_subgroup, twin_metric_subgroup;
    std::string twin_overruled_reason;
    std::optional<TwinSubgroupChoice> twin_choice;
    std::string twin_choice_reason;
    // The twin hypothesis' merge made only for the model to test: written, and reported, only where it chooses it.
    bool twin_for_mr_only = false;
    // The model's own subgroup, where it is not the one above (which the data chose): a merge of its own,
    // made only for the model to test.
    std::optional<TwinSubgroupChoice> model_twin_choice;
    // The perfect-twin hypotheses a refused promotion leaves beside the adopted group, in the scaler's frame
    // (SiblingTwinChoices): reported, and the model's own among them tested as model_twin_choice.
    std::vector<TwinSubgroupChoice> sibling_choices;
    std::string sibling_for_model;   // the one of them whose merge was made for the model, by name (scaler's frame)
    // The --model's kind, from the file alone: a prediction has no placement of its own and goes straight to
    // molecular replacement; an experimental structure's group, where it has fewer rotations than the merge's,
    // asks for the twin hypothesis' merge.
    bool model_predicted = false;
    size_t model_rotations = 0;
    std::optional<gemmi::SpaceGroup> model_group;
    gemmi::UnitCell model_cell;
    if (config_.model && write_output && !geometry_prepass) {
        const SearchModel m = PrepareSearchModel(*config_.model);
        model_predicted = m.failure_reason.empty() && m.predicted;
        if (const gemmi::SpaceGroup *sg = m.st.find_spacegroup(); sg != nullptr && m.st.cell.is_crystal()) {
            model_rotations = sg->operations().sym_ops.size();
            model_group = *sg;
            model_cell = m.st.cell;
        }
    }
    int twin_choice_group_number = 0;   // the adopted group's, when the choice was made
    // A canonical pass the geometry walk is going to replace stops here, where the answer is
    // already in (GeometryWalkTakesRound); it is asked again below, before the analyses. Not with a
    // _process.h5 open: that file is written whole by every pass that opens it.
    if (guard_beside) {
        guard_merge = guard_ahead.get();
        guard_log.ReplayInto(logger);
        record_search_merge(*guard_merge, result);
    }
    if (!writer && GeometryWalkTakesRound(result, p.postrefine_ahead)) {
        logger.Info("The geometry walk will re-integrate at the geometry the post-refinement asks for, "
                    "so this pass stops before its space-group search");
        return true;
    }
    if (postrefine_gathered_future.valid())
        postrefine_gathered_future.wait();   // the search re-indexes the reflections the gather reads
    TimingMark search_mark(logger, "space-group search");
    if (search_space_group) {
        // The engine's next merge is in the group the search picks; until then its last merge's
        // working arrays only sit beside the searches' own (gigabytes on a large cell in P1).
        if (rsm)
            rsm->ReleaseMergeScratch();
        SearchSpaceGroupOptions sg_opts;
        sg_opts.nthreads = static_cast<size_t>(std::max(1, config_.nthreads));
        sg_opts.merge_friedel = experiment_.GetScalingSettings().GetMergeFriedel();
        sg_opts.d_min_limit_A = std::max<double>(
            d_min_search, experiment_.GetScalingSettings().GetHighResolutionLimit_A().value_or(0.0));
        // Constrain the search to subgroups of the lattice (metric) symmetry found by rotation
        // indexing. Centering is not constrained here - it is determined from the absences.
        if (end_msg.rotation_lattice_type.has_value()) {
            sg_opts.lattice_system = end_msg.rotation_lattice_type->crystal_system;
            sg_opts.lattice_centring = end_msg.rotation_lattice_type->centering;
        }
        // The cell the reflections are indexed on, which is what lets the search offer a candidate
        // in a setting other than gemmi's reference one: a setting names the symmetry directions by
        // axis, so a candidate the cell cannot host is refused before it is scored.
        if (result.consensus_cell.has_value())
            sg_opts.cell = gemmi::UnitCell(*result.consensus_cell);
        sg_opts.enumerate_all_settings = true;
        sg_opts.enumerate_all_rotation_sets = true;
        sg_opts.min_primitive_volume_A3 = min_primitive_volume_A3_;
        sg_opts.enumerate_non_sohncke = search_non_sohncke_;
        // The error model this merge was scaled with, so the search's "genuinely present" cut can be
        // read on the counting sigma instead of on the merged one (SearchSpaceGroupOptions::merge_isa).
        // Set per merge, not once: the two arms below are scaled separately and their ISa differ by up
        // to a factor of six. 0 (b not measurable) leaves the cut as the caller set it.
        sg_opts.merge_isa = result.error_model_isa;
        // The all-observation merge made beside everything since the ingest (see rsm_all), and its
        // search started beside this one's: a search reads its merge and its options and nothing
        // else. Whether the all-observation arm is wanted at all is known only from the first arm
        // (below), so nothing of it reaches the run before then. A merge that failed beside the
        // others is made again where it is wanted, in series, as it would have been without it.
        // The first arm's search runs beside the wait for that merge and the search on it.
        TimingMark first_arm_mark(logger, "SearchSpaceGroup (first arm)");
        auto first_search_ahead = std::async(std::launch::async, [&merged = sm.merged, sg_opts] {
            return SearchSpaceGroup(merged, sg_opts);
        });
        std::optional<RotationScaleMerge::Result> all_merge;
        std::future<SearchSpaceGroupResult> all_search_ahead;
        if (rsm_all && !all_arm_ahead.valid())
            all_arm_ahead = start_all_arm();   // not beside the merges above (the host budget): now
        if (all_arm_ahead.valid()) {
            TimingMark wait_mark(logger, "wait for the all-observation merge");
            try {
                all_merge = all_arm_ahead.get();
            } catch (const std::exception &e) {
                logger.Warning("Space-group search: the all-observation merge beside the others failed ({}); "
                               "it is made again in series", e.what());
                rsm_all.reset();   // what it holds of the card goes back first
            }
            wait_mark.Stop();
        }
        // The twinning evidence measured before any promotion (see the decisions below), on the merge the arms
        // carry forward - the all-observation one wherever it is there. Where the final merge is being made
        // ahead, nothing else is left to hide that measurement behind, so it starts here, on a copy of the
        // all-observation merge, beside the searches, and is taken below where that merge is carried forward
        // in the same cell and centring.
        const auto pre_promotion_analysis = [nthreads = config_.nthreads](const std::vector<MergedReflection> &merged,
                                                                          std::optional<UnitCell> cell, char centring) {
            TranslationalNCSResult tncs;
            if (cell)
                tncs = AnalyzeTranslationalNCS(merged, gemmi::UnitCell(*cell), nullptr, 30, 0, nthreads);
            auto twinning = AnalyzeTwinning(merged, nullptr, 20, TranslationalNCSVectorForLTest(tncs), centring);
            return std::make_pair(tncs, twinning);
        };
        const std::optional<UnitCell> early_cell = result.consensus_cell;
        const char early_centring = end_msg.rotation_lattice_type.has_value()
                                    ? end_msg.rotation_lattice_type->centering : 'P';
        std::future<std::pair<TranslationalNCSResult, TwinningAnalysisResult>> pre_promotion_early;
        bool all_merge_carried = false;
        if (all_merge && !cards_ahead.empty())
            pre_promotion_early = std::async(std::launch::async, [pre_promotion_analysis, merged = all_merge->merged,
                                                                  early_cell, early_centring] {
                return pre_promotion_analysis(merged, early_cell, early_centring);
            });
        if (all_merge) {
            SearchSpaceGroupOptions all_opts = sg_opts;
            all_opts.merge_isa = all_merge->isa;   // as take_merge leaves it below
            all_search_ahead = std::async(std::launch::async, [&merged = all_merge->merged, all_opts] {
                return SearchSpaceGroup(merged, all_opts);
            });
        }
        auto sg_search = first_search_ahead.get();
        first_arm_mark.Stop();
        // The searches' group, merged ahead as well where it is not the one the pre-pass predicted and a card
        // is left for it: the pre-pass's merge is of a third of the frames, and a screw axis its few axial
        // reflections could not settle is read here on all of them. Where the all-observation arm is merged, its
        // search is waited for first, and the group is that of the arm with the larger point group, the
        // all-observation one's on a tie, as the rule below takes them: the first arm alone answered the lower
        // group of the two - a 2 where all the observations confirm 222 - and its merge ahead was never taken.
        // Where the arm has no group either, nothing is merged ahead - the decisions are what will make one.
        const auto merge_ahead_searched = [&](const SearchSpaceGroupResult &r, const char *arm) {
            if (r.best_space_group && merges_ahead.size() < cards_ahead.size()
                && std::none_of(merges_ahead.begin(), merges_ahead.end(), [&](const MergeAhead &m) {
                       return std::strcmp(m.group.hall, r.best_space_group->hall) == 0; })) {
                logger.Debug("Final merge ahead: the {} finds {}", arm, r.best_space_group->xhm());
                merge_ahead(*r.best_space_group);
            }
        };
        if (!all_merge)
            merge_ahead_searched(sg_search, "first arm");

        // The Lorentz-filtered arm's merge, kept past the point where the all-observation one
        // replaces it. The metric re-ask below is a search like any other and answers to the same
        // two-arm rule: a promotion is refused by the most damning statistic it can be shown, and
        // only one of the two merges has to be starved for that to happen.
        std::vector<MergedReflection> merged_filtered;
        // ...and that arm's OWN ISa. sg_opts.merge_isa is re-set below for the all-observation
        // merge, and the two differ by up to a factor of six, so the re-ask has to keep this one
        // or it judges the filtered merge's "genuinely present" cut on the other arm's error model.
        double merged_filtered_isa = 0.0;

        // Second opinion from a merge that keeps only well-measured observations (see
        // RotationScaleMerge::search_min_zeta). Where the two disagree the all-observation merge
        // decides. The filter earns its place because a reflection that crosses the Ewald sphere
        // near-tangentially is measured worst, and a handful of bad measurements can make a real
        // operator look like a twin law; but it discards 40-80% of the observations, which starves
        // the operator correlations. Both failure directions are real - the filtered arm has been
        // seen to lose an operator the full merge confirms, and, at geometries away from the ones
        // this comparison was first checked on, to confirm one the full merge refuses. So the two
        // are split rather than ranked: whichever arm finds the LARGER point group decides which
        // rotations are real, because a promotion is refused by the most damning statistic it can
        // be shown and only one arm has to be starved for that to happen, while the ABSENCES are
        // always judged on the all-observation merge, which is the only one holding the weak
        // reflections a systematic absence is made of. The vetoes are NOT kept per arm: a promotion
        // one arm refused on its twin gates (H ratio, added-operator R) is adopted when the other arm
        // confirms it, because the higher order wins. That held on one real twin at three frame
        // ranges, where both arms refused, but an H3 partial twin has been seen refused by the
        // all-observation arm on both twin gates and promoted to R32 by the filtered one. So the
        // losing arm's refusal is logged and carried to the report below; the rule is unchanged.
        if (rsm && rsm->GetSearchMinZeta() > 0.0 && !sg_search.point_group_hm.empty()) {
            ScaleMergeResult sm_all;
            SearchSpaceGroupResult alt;
            merged_filtered_isa = sg_opts.merge_isa;     // the filtered arm's, before it is replaced
            if (all_merge) {
                TimingMark all_arm_mark(logger, "SearchSpaceGroup (all-observation arm, wait)");
                alt = all_search_ahead.get();
                all_arm_mark.Stop();
                merge_ahead_searched(sg_search.point_group_order > alt.point_group_order ? sg_search : alt,
                                     sg_search.point_group_order > alt.point_group_order ? "first arm" : "all-observation arm");
                phase("Scale/combine/merge (P1, all observations)");
                all_arm_log.ReplayInto(logger);
                rsm_all->WriteBackPerFrameScale();
                sm_all = take_merge("P1, all observations", true, std::move(*all_merge));
                sg_opts.merge_isa = result.error_model_isa;   // this arm's own error model
            } else {
                const double zeta = rsm->GetSearchMinZeta();
                rsm->SetSearchMinZeta(0.0);
                sm_all = scale_and_merge("P1, all observations", true);
                rsm->SetSearchMinZeta(zeta);
                rsm->ReleaseMergeScratch();   // as before the first arm's search
                sg_opts.merge_isa = result.error_model_isa;   // this arm's own error model
                TimingMark all_arm_mark(logger, "SearchSpaceGroup (all-observation arm)");
                alt = SearchSpaceGroup(sm_all.merged, sg_opts);
                all_arm_mark.Stop();
            }
            // The order of the point group each arm confirmed. Read from the search, not from the
            // space group it went on to pick: Stage B leaves best_space_group unset when no
            // candidate has enough absences to be eligible, which is common on the filtered arm
            // precisely because the filter removes the weak reflections the absences live in. An
            // arm that confirmed 422 would then have scored 0 and lost to a P2 arm - a demotion,
            // reported as "taking the higher symmetry".
            const auto order_of = [](const SearchSpaceGroupResult &r) { return r.point_group_order; };
            logger.Info("Space-group search: all-observation merge -> {} (order {}), "
                        "Lorentz-filtered -> {} (order {})",
                        alt.point_group_hm.empty() ? "?" : alt.point_group_hm, order_of(alt),
                        sg_search.point_group_hm.empty() ? "?" : sg_search.point_group_hm,
                        order_of(sg_search));
            // The screw/centering determination in particular comes from the merge with all the
            // observations, because systematic absences are decided by the WEAK reflections and the
            // filter throws most of them away. Preferring the filtered arm on a tie cost four
            // crystals their screw axes (P2(1) read as P2) for exactly that reason, with the point
            // group and every intensity statistic identical.
            // Checked while both arms are still intact - below, the all-observation arm is adopted
            // by value and the two become the same result.
            // Which point group, by its symmorphic representative rather than by name - gemmi calls
            // both P321 and P312 "32", so two arms that disagree about WHICH 2-folds are real read
            // as agreeing. By the representative's full symbol rather than its NUMBER, for the same
            // reason one level down: P 1 2 1 and P 1 1 2 are both number 3 and put their 2-fold on
            // different axes. Empty when no point group was chosen.
            const auto pg_of = [](const SearchSpaceGroupResult &r) {
                return r.point_group_representative.has_value() ? r.point_group_representative->xhm()
                                                                : std::string();
            };
            if (order_of(alt) > 0 && order_of(alt) == order_of(sg_search)
                && pg_of(alt) != pg_of(sg_search)) {
                // Same order, different symmetry: the two merges disagree about WHICH operators are
                // real, and neither is higher, so there is nothing to prefer. Say so instead of
                // picking silently - the two imply different molecular-replacement searches, and
                // trying both is cheap next to processing the data again.
                const std::string a = alt.best_space_group.has_value()
                                      ? alt.best_space_group->short_name() : alt.point_group_hm;
                const std::string b = sg_search.best_space_group.has_value()
                                      ? sg_search.best_space_group->short_name() : sg_search.point_group_hm;
                const std::string msg = fmt::format(
                    "Space group is AMBIGUOUS between {} and {} (point groups {} and {}, the same "
                    "order): the merge of all observations and the merge of only the well-measured "
                    "ones each support one of them, and neither is the higher symmetry, so the data "
                    "do not decide. Processing continues in {} (the all-observation choice); "
                    "molecular replacement in both is what settles it, and a re-run with -S {} "
                    "forces the other one.",
                    a, b, alt.point_group_hm, sg_search.point_group_hm, a, b);
                logger.Warning("{}", msg);
                stats_text << "  !! " << msg << "\n\n";
                result.warnings.push_back({PathologyCode::SYMMETRY_AMBIGUITY, msg});
            }
            // The arm whose lower answer is about to be overridden, and why it stopped there. A
            // refusal by a consistency gate is the case that matters: the higher group is adopted
            // anyway, and without this nothing in the output says a gate ever fired.
            const auto overridden = [&](const SearchSpaceGroupResult &lower, const char *lower_name,
                                        const char *higher_name) {
                std::string msg;
                if (!lower.refused_point_group_hm.empty())
                    msg = fmt::format("the {} merge REFUSED {} ({}); overridden, because the {} merge "
                                      "confirmed the higher point group", lower_name,
                                      lower.refused_point_group_hm, lower.refused_reason, higher_name);
                else
                    msg = fmt::format("the {} merge did not confirm the operators of the higher point "
                                      "group (no gate refused it); the {} merge did", lower_name,
                                      higher_name);
                logger.Warning("Space-group search: {}", msg);
                result.space_group_arm_override = msg;
            };
            // A refusal is not simply outvoted by the other arm's confirmation: the gates read
            // the operators' own disagreement, which a partial twin at a fraction the other arm's
            // coverage happens to hide passes there (an H3 partial twin promoted to R32 by the
            // filtered arm; a P31 one to P3121 by the all-observation arm). What decides is the
            // twin-immune zone of the added operators, read on the all-observation P1 merge
            // (TwinZoneVerdict): acentric with margin and the refusal stands, on all observations;
            // centric with margin and the higher group is taken as before; undecided and the rule
            // stays as it was.
            int zone_verdict = 0;
            if (order_of(alt) > order_of(sg_search)) {
                logger.Info("Space-group search: all-observation merge supports {} where the "
                            "Lorentz-filtered one supports {} - taking the higher symmetry",
                            alt.point_group_hm, sg_search.point_group_hm);
                overridden(sg_search, "Lorentz-filtered", "all-observation");
                zone_verdict = !sg_search.refused_point_group_hm.empty()
                               ? TwinZoneVerdict(sm_all.merged, gemmi::UnitCell(*result.consensus_cell), alt,
                                                 sg_search, result) : 0;
                if (zone_verdict < 0) {
                    logger.Warning("Space-group search: the Lorentz-filtered merge's refusal of {} "
                                   "STANDS - the twin-immune zone of its added operators reads "
                                   "acentric; keeping {}, judged on all observations",
                                   sg_search.refused_point_group_hm, sg_search.point_group_hm);
                    sg_opts.fixed_point_group = sg_search.point_group_representative;
                    auto lower = SearchSpaceGroup(sm_all.merged, sg_opts);
                    sg_opts.fixed_point_group.reset();
                    lower.refused_point_group_hm = sg_search.refused_point_group_hm;
                    lower.refused_reason = sg_search.refused_reason + ", and its twin-immune zone reads acentric";
                    lower.refused_point_group_representative = sg_search.refused_point_group_representative;
                    lower.refused_by_twin_gate = true;
                    lower.refused_twin_fraction = sg_search.refused_twin_fraction;
                    alt = std::move(lower);
                }
            }
            if (order_of(alt) < order_of(sg_search)
                && !alt.refused_point_group_hm.empty()
                && TwinZoneVerdict(sm_all.merged, gemmi::UnitCell(*result.consensus_cell), sg_search, alt,
                                   result) < 0) {
                logger.Warning("Space-group search: the all-observation merge's refusal of {} STANDS "
                               "- the twin-immune zone of its added operators reads acentric; keeping {}",
                               alt.refused_point_group_hm, alt.point_group_hm);
                overridden(alt, "all-observation", "Lorentz-filtered");
                result.space_group_arm_override += " - but the refusal stands (see TWIN_ZONE_DECISION)";
                alt.refused_reason += ", and its twin-immune zone reads acentric";
                sg_search = alt;
            } else if (order_of(alt) < order_of(sg_search)) {
                // The filtered arm found symmetry the all-observation arm did not. Discarding it
                // was costing real point groups: over the corpus the two arms disagree on eight
                // crystals and the higher one is right on all eight, because the filter removes
                // the near-tangential observations that make a genuine operator look like a twin,
                // and a promotion is refused by the most damning statistic it can be shown.
                //
                // But the two halves of the answer do not come from the same place. The filtered
                // merge is deliberately starved, and ABSENCES live in the weak reflections it
                // throws away - adopting its result whole recovers the point group and loses the
                // screw (a P6_5 crystal comes back P6). So the point group is taken from the arm
                // that found it and the absences are re-judged here, on every observation. That
                // is what fixed_point_group is for: Stage A still runs and still reports what it
                // would have refused, only the choice is overridden.
                overridden(alt, "all-observation", "Lorentz-filtered");
                sg_opts.fixed_point_group = sg_search.point_group_representative;
                auto split = SearchSpaceGroup(sm_all.merged, sg_opts);
                sg_opts.fixed_point_group.reset();
                logger.Info("Space-group search: Lorentz-filtered merge supports {} where the "
                            "all-observation one supports {} - taking the higher symmetry, and "
                            "judging its absences on all observations -> {}",
                            sg_search.point_group_hm, alt.point_group_hm,
                            split.best_space_group.has_value() ? split.best_space_group->xhm()
                                                               : split.point_group_hm);
                sg_search = std::move(split);
            } else {
                sg_search = alt;
            }
            // The all-observation merge is the one carried forward: it is what the
            // pre-promotion twinning numbers below are measured on, and the filtered merge is the
            // second opinion reported above.
            merged_filtered = std::move(sm.merged);
            sm = std::move(sm_all);
            all_merge_carried = all_merge.has_value();
        }

        // The arm merged beside the search is done with - or was not needed - before anything below
        // changes the experiment it reads, and its card memory goes back before the merges below.
        if (all_search_ahead.valid())
            all_search_ahead.wait();
        all_merge.reset();
        rsm_all.reset();

        // The walk's indexing probes, which the fit starts as it ends, run beside the search; where
        // their answer came in during its arms, a pass the walk replaces stops here, before the
        // decisions and the merge in the adopted group. Nothing waits for it.
        if (!writer && GeometryWalkTakesRound(result, p.postrefine_ahead)) {
            logger.Info("The geometry walk will re-integrate at the geometry the post-refinement asks for, "
                        "so this pass stops after its space-group search arms");
            return true;
        }

        // Everything from here to the adopted group's merge: the lattice re-asks and the choices
        // between the candidates the arms left.
        TimingMark decisions_mark(logger, "space-group decisions");

        // Twinning evidence measured BEFORE any promotion, on the P1/subgroup merge the search was
        // given. Reported alongside the post-adoption analysis: once a higher Laue class has been
        // adopted, its own twinning test can only say "no twin law exists within this class", which
        // is circular - the promotion is what a twin would have caused. These numbers are not.
        //
        // Measured as the post-adoption test is: with the pseudo-translation of this same merge
        // declared, so the L-test can be repaired for it, and - the merge being in P1 - without the
        // reflections the lattice centring extinguishes, which an R lattice in its hexagonal cell
        // still carries (two thirds of them, and every axis step lands on one).
        //
        // Nothing reads these before the adopted group's merge below, and nothing writes this merge
        // until that merge replaces it, so they are measured beside it rather than ahead of it. The
        // cell is taken now: a change of basis committed below replaces it.
        const char lattice_centring = end_msg.rotation_lattice_type.has_value()
                                      ? end_msg.rotation_lattice_type->centering : 'P';
        auto pre_promotion = pre_promotion_early.valid() && all_merge_carried && early_cell == result.consensus_cell
                             && early_centring == lattice_centring
                ? std::move(pre_promotion_early)
                : std::async(std::launch::async, [&merged = sm.merged, cell = result.consensus_cell, lattice_centring,
                                                  pre_promotion_analysis] {
            return pre_promotion_analysis(merged, cell, lattice_centring);
        });
        TranslationalNCSResult pre_tncs;
        const auto join_pre_promotion = [&] {
            auto [tncs, twinning] = pre_promotion.get();
            pre_tncs = tncs;
            result.pre_promotion_tncs_measured = tncs.measurable;
            result.pre_promotion_twinning = twinning;
            if (twinning.twinning_suspected)
                logger.Warning("Twinning indicators BEFORE the space-group decision (subgroup merge): "
                               "<|L|> = {:.3f}, second moment = {:.3f} (untwinned 0.500 / 2.00) - if the "
                               "search promoted the point group, treat the promotion with suspicion",
                               twinning.mean_abs_l, twinning.second_moment);
        };
        promoted_point_group = !sg_search.point_group_hm.empty() && sg_search.point_group_hm != "1";
        if (!sg_search.refused_point_group_hm.empty())
            logger.Warning("Higher symmetry {} was confirmed by the operator correlations but refused: "
                           "{}. Processing in the lower symmetry (the recoverable direction).",
                           sg_search.refused_point_group_hm, sg_search.refused_reason);

        // Miller-index reindex under a change of basis: (h,k,l)_conv = reindex * (h,k,l)_prim.
        const auto reindex_hkl = [](auto &r, const gemmi::Mat33 &m) {
            const double h = r.h, k = r.k, l = r.l;
            r.h = static_cast<int32_t>(std::lround(m.a[0][0] * h + m.a[0][1] * k + m.a[0][2] * l));
            r.k = static_cast<int32_t>(std::lround(m.a[1][0] * h + m.a[1][1] * k + m.a[1][2] * l));
            r.l = static_cast<int32_t>(std::lround(m.a[2][0] * h + m.a[2][1] * k + m.a[2][2] * l));
        };

        // Intensity-based centred-lattice test (XDS CORRECT / POINTLESS style). When the indexer
        // demoted to a primitive/triclinic cell but the metric is pseudo-symmetric, the point-group
        // search above tested no operators (its candidate set is bounded by the indexer's lattice).
        // A genuinely centred lattice and a merely pseudo-symmetric triclinic one are indistinguishable
        // from spot POSITIONS - the 2-fold is an INTENSITY property - so decide it here, after P1
        // integration: reindex the P1-merged data to the metric candidate's conventional setting and
        // re-run the search. The I(h) vs I(Rh) correlation confirms a real centred lattice (high CC ->
        // commit the centring) and rejects a pseudo-symmetric triclinic (low CC -> stays P1, no reindex).
        std::optional<gemmi::Mat33> commit_reindex;
        std::optional<UnitCell> commit_cell;
        std::optional<CrystalLattice> commit_lattice;
        std::optional<LatticeMessage> commit_lattice_type;
        // Only a demoted (triclinic) indexing result reaches here with a primitive cell - that is both
        // the case the point-group search could not test (a triclinic holohedry offers no operators)
        // and the case where LatticeSearch's Niggli reduction is valid (it assumes a primitive input).
        const bool searched_trivial = !sg_search.best_space_group || sg_search.best_space_group->number == 1;
        const bool demoted_triclinic = end_msg.rotation_lattice_type.has_value()
            && end_msg.rotation_lattice_type->crystal_system == gemmi::CrystalSystem::Triclinic;
        if (searched_trivial && demoted_triclinic && end_msg.rotation_lattice.has_value()) {
            // The metric only generates the candidate; the intensity CC gate below makes the decision
            // (a false pseudo-symmetry is rejected by the correlation).
            const auto cand = LatticeSearch(*end_msg.rotation_lattice);
            // The candidate comes from the Niggli character table, which names a class on relative
            // tolerances (3 deg). Le Page measures each two-fold's obliquity on the lattice itself, at
            // the bound every other metric question of the run is put at (LATTICE_MAX_OBLIQUITY_DEG).
            // Where it finds fewer rotations than the candidate's holohedry the lattice does not host
            // that class, and what the intensities could confirm is a pseudo-symmetry: measured on a
            // triclinic crystal whose C-monoclinic two-fold is 1.7 deg oblique (the angle XDS refines
            // as well), C2 was adopted at operator CC 0.46 and written on a cell the group cannot
            // describe. So it is not asked here; the metric re-ask below asks Le Page's own class.
            const auto metric = LePageLattice(*end_msg.rotation_lattice);
            const bool metric_hosts = metric
                    && static_cast<size_t>(metric->n_operators) >= HolohedryRotations(cand.system);
            if (!metric_hosts && cand.system != gemmi::CrystalSystem::Triclinic)
                logger.Info("Centred-lattice test: the cell's character names a {} lattice, but some of its two-folds "
                            "are more than {:.1f} deg oblique (Le Page finds {} rotation(s)), so the lattice "
                            "does not host it and it is not offered to the intensities",
                            gemmi::crystal_system_str(cand.system), LATTICE_MAX_OBLIQUITY_DEG,
                            metric ? metric->n_operators : 0);
            // Exact integer reindex from the indexed setting straight to the candidate conventional
            // setting: P[i][j] = conv_real[i] . rot_reciprocal[j]. Derived from the two lattices, so it
            // holds even if the refined indexed cell is not exactly LatticeSearch's Niggli cell (whose
            // primitive_reduced->conventional reindex would otherwise be applied in the wrong setting).
            const Coord cv[3] = {cand.conventional.Vec0(), cand.conventional.Vec1(), cand.conventional.Vec2()};
            const Coord rs[3] = {end_msg.rotation_lattice->Astar(), end_msg.rotation_lattice->Bstar(),
                                 end_msg.rotation_lattice->Cstar()};
            gemmi::Mat33 reindex;
            double reindex_res = 0.0;
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j < 3; ++j) {
                    const double v = cv[i] * rs[j];
                    reindex.a[i][j] = std::round(v);
                    reindex_res = std::max(reindex_res, std::fabs(v - reindex.a[i][j]));
                }
            if (metric_hosts && cand.system != gemmi::CrystalSystem::Triclinic && reindex_res < 0.1) {
                std::vector<MergedReflection> merged_c = sm.merged;
                for (auto &m : merged_c)
                    reindex_hkl(m, reindex);
                SearchSpaceGroupOptions o2 = sg_opts;
                o2.lattice_system = cand.system;
                o2.lattice_centring = cand.centering;
                // The centring cannot be confirmed from absences here (integrated in the primitive
                // cell, so the centring-absent reflections do not exist) - it is metric-determined,
                // and only groups with it are offered (centring_from_lattice).
                o2.centring_from_lattice = true;
                o2.cell = gemmi::UnitCell(cand.conventional.GetUnitCell());
                const auto s2 = SearchSpaceGroup(merged_c, o2);
                if (s2.best_space_group.has_value() && s2.best_space_group->number > 1) {
                    const gemmi::SpaceGroup chosen = *s2.best_space_group;
                    sg_search = s2;
                    commit_reindex = reindex;
                    commit_cell = cand.conventional.GetUnitCell();
                    commit_lattice = end_msg.rotation_lattice->Multiply(reindex);
                    commit_lattice_type = LatticeMessage{ .centering = cand.centering,
                        .niggli_class = end_msg.rotation_lattice_type->niggli_class,
                        .crystal_system = cand.system };
                    // Say so at the point of decision. The point group here is confirmed
                    // from the intensities, but the centering is not and cannot be - the
                    // reflections it extinguishes were never measured. (The report warns
                    // about it too, from the candidate's centering_untested flag, which
                    // survives into the pass that is written.)
                    // Only for a CENTRED candidate: a primitive one extinguishes nothing, so
                    // there is no untested absence class to warn about. Before the enumeration
                    // was widened this branch could only ever adopt a centred group, so the
                    // condition was implicit.
                    if (cand.centering != 'P')
                        logger.Warning("The {} centering of {} comes from the lattice METRIC, "
                                       "not from the intensities: the crystal is indexed on "
                                       "the primitive sub-cell, so the reflections a "
                                       "{}-centred lattice extinguishes were never predicted "
                                       "or integrated. The point group ({}) IS confirmed, by "
                                       "the operator correlations.",
                                       cand.centering, chosen.short_name(), cand.centering,
                                       s2.point_group_hm);
                }
            }
        }

        // A CLASS DECIDED BY ROUNDING. LatticeSearch names the Bravais class by Niggli-reducing the
        // indexed cell and looking the reduced cell up in the 44 lattice characters. For a lattice
        // whose Buerger cells straddle the Niggli type-I/type-II boundary that lookup is a coin
        // flip - an F-centred cubic lattice has reduced forms on both sides, the two sides carry
        // different characters, and which side the reduction lands on is decided by the last digits
        // of whatever refinement produced the cell rather than by the data. Measured on such a
        // lattice: 43% cubic F, 36% tetragonal I, 21% orthorhombic I, and the split is flat over a
        // factor of ten in the noise. The class then caps the point-group search
        // (SearchSpaceGroupOptions::lattice_system), so from the I-centred sub-cell the cubic
        // three-fold is never enumerated and the run reports that nothing was refused - which is
        // accurate, because nothing was asked.
        //
        // Le Page's two-fold search has no such key: it measures each rotation's obliquity on the
        // lattice itself, in a primitive basis, and the conventional cell is then built from the
        // axes of the rotations it found. Where it carries more rotations than the adopted class's
        // holohedry, offer its conventional cell as a SECOND lattice candidate - reindex the merge
        // into it and run the same search there, with every gate live. This only ever ASKS. The
        // reindex is committed if and only if the search in the new setting confirms a strictly
        // higher point group, and the centring the new cell describes, on these intensities; a
        // pseudo-symmetric metric fails that and the answer already in hand stands.
        //
        // Asked whether or not the centred-lattice test above already committed. What that test
        // adopts is a lattice class of its own, and a class it settled from a triclinic indexing is
        // exactly the kind that can still be short of the metric's - so the question here is not
        // answered by its having run. The two cannot disagree: the ask below only ever replaces the
        // answer in hand with a STRICTLY higher point group, and it writes all four commit_ values
        // together, so the group, the cell and the lattice type stay one answer.
        //
        // A cell given with -C fixes the crystal system, and the indexer already holds it there, so
        // a higher class is never asked: the search stays within the system the cell names. The run made
        // again with the lattice held triclinic asks: what it holds is the geometry, not the answer.
        if (end_msg.rotation_lattice.has_value() && end_msg.rotation_lattice_type.has_value()
            && (!experiment_.GetIndexingSettings().GetFixedLatticeSystem() || triclinic_hypothesis_)) {
            TimingMark metric_mark(logger, "metric lattice re-ask");
            // The merge is indexed on the lattice the indexer named, whatever has been committed
            // since, so the metric is measured on the primitive form of THAT one.
            const CrystalLattice primitive =
                    end_msg.rotation_lattice->ToPrimitive(end_msg.rotation_lattice_type->centering);
            // The lattice class a search has already been given - the indexer's, or the one the
            // centred-lattice test above committed. It bounds what any search so far could
            // ENUMERATE, which is what says whether the metric's own class is a new question.
            const gemmi::CrystalSystem asked_system = commit_lattice_type
                    ? commit_lattice_type->crystal_system
                    : end_msg.rotation_lattice_type->crystal_system;
            const size_t asked_rotations = HolohedryRotations(asked_system);
            const auto metric = LePageLattice(primitive);

            // Ask the intensities about ONE lattice the metric offers: reindex the merge into its
            // conventional setting and run the same search there, with every gate of that search
            // live. It commits if and only if the search confirms a strictly higher point group and
            // the centring the new cell describes. Called at most twice - the metric's own cell,
            // then the sub-lattice below - and only the ask that adopts sets commit_reindex, so the
            // second never runs against an answer the first already took.
            const auto ask_metric_lattice = [&](const LePageResult &cand, bool sub_lattice) {
                // Exact integer reindex from the indexed setting to the candidate's conventional
                // one, P[i][j] = conv_real[i] . rot_reciprocal[j], as in the centred-lattice test
                // above.
                const Coord cv[3] = {cand.conventional.Vec0(), cand.conventional.Vec1(),
                                     cand.conventional.Vec2()};
                const Coord rs[3] = {end_msg.rotation_lattice->Astar(), end_msg.rotation_lattice->Bstar(),
                                     end_msg.rotation_lattice->Cstar()};
                gemmi::Mat33 reindex;
                double reindex_res = 0.0;
                for (int i = 0; i < 3; ++i)
                    for (int j = 0; j < 3; ++j) {
                        const double v = cv[i] * rs[j];
                        reindex.a[i][j] = std::round(v);
                        reindex_res = std::max(reindex_res, std::fabs(v - reindex.a[i][j]));
                    }
                if (reindex_res >= 0.1)
                    return;

                SearchSpaceGroupOptions o2 = sg_opts;
                o2.lattice_system = cand.system;
                o2.lattice_centring = cand.centering;
                // The centring cannot be read from the absences in this setting: reindexing into the
                // metric candidate's conventional cell leaves its centring-absent class holding no
                // data at all, so only groups with that centring are offered. Otherwise a crystal
                // whose reflections of some other centring's absent class are merely weak (a
                // rock-salt structure's all-odd class, the difference of its two scatterers) had that
                // centring picked, a lattice smaller than the one integrated, and a promotion the
                // intensities DID confirm was refused for naming it.
                o2.centring_from_lattice = true;
                o2.cell = gemmi::UnitCell(cand.conventional.GetUnitCell());
                const auto reindexed = [&](const std::vector<MergedReflection> &in) {
                    std::vector<MergedReflection> out = in;
                    for (auto &m : out)
                        reindex_hkl(m, reindex);
                    return out;
                };
                const auto merged_all = reindexed(sm.merged);
                auto s2 = SearchSpaceGroup(merged_all, o2);
                // The same two-arm rule the search above follows: the Lorentz-filtered merge can
                // confirm an operator the all-observation one refuses, because the filter removes
                // the near-tangential measurements that make a genuine operator look like a twin.
                // Where it finds the larger point group, the absences are still judged on all
                // observations, with the point group pinned.
                // And the same twin-immune zone verdict on a refusal the other arm would outvote:
                // a P31 partial twin whose 32 the rule above had refused on the zone was promoted
                // by this ask's filtered arm - the same override, one copy later.
                if (!merged_filtered.empty()) {
                    SearchSpaceGroupOptions of = o2;
                    of.merge_isa = merged_filtered_isa;   // this arm's own error model
                    auto filtered = SearchSpaceGroup(reindexed(merged_filtered), of);
                    const auto refusal_stands = [&](const SearchSpaceGroupResult &higher,
                                                    SearchSpaceGroupResult &lower) {
                        if (higher.point_group_order <= lower.point_group_order
                            || lower.refused_point_group_hm.empty()
                            || TwinZoneVerdict(merged_all, *o2.cell, higher, lower, result) >= 0)
                            return false;
                        logger.Warning("Space-group search (metric lattice): the refusal of {} STANDS - the "
                                       "twin-immune zone of its added operators reads acentric; keeping {}",
                                       lower.refused_point_group_hm, lower.point_group_hm);
                        lower.refused_reason += ", and its twin-immune zone reads acentric";
                        return true;
                    };
                    if (filtered.point_group_order > s2.point_group_order && !refusal_stands(filtered, s2)) {
                        o2.fixed_point_group = filtered.point_group_representative;
                        s2 = SearchSpaceGroup(merged_all, o2);
                        o2.fixed_point_group.reset();
                    } else if (refusal_stands(s2, filtered)) {
                        o2.fixed_point_group = filtered.point_group_representative;
                        auto lower = SearchSpaceGroup(merged_all, o2);
                        o2.fixed_point_group.reset();
                        lower.refused_point_group_hm = filtered.refused_point_group_hm;
                        lower.refused_reason = filtered.refused_reason;
                        lower.refused_point_group_representative = filtered.refused_point_group_representative;
                        lower.refused_by_twin_gate = true;
                        lower.refused_twin_fraction = filtered.refused_twin_fraction;
                        s2 = std::move(lower);
                    }
                }
                bool higher = s2.best_space_group.has_value()
                              && s2.point_group_order > sg_search.point_group_order;
                // A promotion over a refusal is arbitrated by the twin-immune zone of the added
                // operators (TwinZoneVerdict), here as where the two arms disagree: where a twin
                // gate of the search in hand refused a higher group, this ask reopens the question
                // that gate answered, for whichever of the refused group's operators the new
                // lattice holds, and its own search cannot answer it - the gates there are relative
                // too, and a twin law or a pseudo-symmetry the refused group's other operators
                // diluted passes them alone. Measured on a monoclinic crystal on a hexagonal metric,
                // a pseudo-merohedral twin: 622 refused on the added-operator R, the C-centred
                // orthorhombic sub-lattice then asked, its two in-plane two-folds at R 0.061 against
                // 0.045 for the genuine screw, and C 2 2 21 adopted with the zone of those two-folds
                // reading acentric. The group in hand is carried into the candidate's setting for
                // it: h -> Q h with Q the reindex from the basis it was found in (read where GEMMI's
                // table names the result, as every setting the search enumerates is).
                std::string zone_refusal;
                if (higher && sg_search.refused_by_twin_gate && sg_search.point_group_representative) {
                    gemmi::Mat33 q = reindex;
                    if (commit_reindex)
                        q = reindex.multiply(commit_reindex->inverse());
                    const gemmi::Mat33 q_inv = q.inverse();
                    gemmi::GroupOps lower_ops;
                    lower_ops.cen_ops = gemmi::centring_vectors(cand.centering);
                    for (const auto &op : sg_search.point_group_representative->operations().sym_ops) {
                        // apply_to_hkl uses rot^T, so the Miller-index matrix of op is rot^T / DEN.
                        gemmi::Mat33 m;
                        for (int i = 0; i < 3; ++i)
                            for (int j = 0; j < 3; ++j)
                                m.a[i][j] = static_cast<double>(op.rot[j][i]) / gemmi::Op::DEN;
                        const gemmi::Mat33 m_new = q.multiply(m).multiply(q_inv);
                        gemmi::Op op_new = gemmi::Op::identity();
                        for (int i = 0; i < 3; ++i)
                            for (int j = 0; j < 3; ++j)
                                op_new.rot[i][j] = static_cast<int>(std::lround(m_new[j][i])) * gemmi::Op::DEN;
                        lower_ops.sym_ops.push_back(op_new);
                    }
                    if (const gemmi::SpaceGroup *lower_sg = gemmi::find_spacegroup_by_ops(lower_ops)) {
                        SearchSpaceGroupResult lower = sg_search;
                        lower.point_group_representative = *lower_sg;
                        if (TwinZoneVerdict(merged_all, *o2.cell, s2, lower, result) < 0) {
                            zone_refusal = sg_search.refused_point_group_hm + " was refused (" +
                                           sg_search.refused_reason + "), and the twin-immune zone of the "
                                           "operators this group adds reads acentric";
                            higher = false;
                        }
                    }
                }
                const auto &uc = cand.conventional.GetUnitCell();
                // The two asks are told apart by what they were asked against: the class a search
                // has already been given, or the rotations the intensities have actually confirmed.
                const std::string preamble =
                    "The cell metric carries " + std::to_string(metric->n_operators) +
                    (sub_lattice
                     ? " rotations where the intensities have confirmed " +
                       std::to_string(sg_search.point_group_order) +
                       ", so the search was asked again on a SUB-lattice of the metric - the "
                       "largest one whose two-folds these intensities confirm one by one, carrying " +
                       std::to_string(cand.n_operators) + " of those rotations"
                     : " rotations where the " + std::string(gemmi::crystal_system_str(asked_system)) +
                       " lattice in hand has " + std::to_string(asked_rotations) +
                       ", so the search was asked again on the metric's own cell");
                logger.Info("{} (a={:.3f} b={:.3f} c={:.3f} alpha={:.2f} beta={:.2f} "
                            "gamma={:.2f}, centring {}, worst obliquity {:.3f} deg): {} (order "
                            "{} against {}){}",
                            preamble,
                            uc.a, uc.b, uc.c, uc.alpha, uc.beta, uc.gamma, cand.centering,
                            cand.max_obliquity_deg,
                            s2.best_space_group.has_value() ? s2.best_space_group->xhm() : "nothing",
                            s2.point_group_order, sg_search.point_group_order,
                            higher ? " - adopted"
                                   : !zone_refusal.empty() ? " - keeping the group already found; " + zone_refusal
                                   : (s2.refused_reason.empty()
                                      ? " - the intensities do not support it, keeping the "
                                        "group already found"
                                      : " - keeping the group already found; " + s2.refused_reason));
                if (higher) {
                    // The group of the lattice in hand, carried into the new setting: the subgroup of
                    // the twin-law merge, should this promotion stand on twin-like data or over a
                    // refusal by a twin gate (see twin_choice).
                    if (sg_search.best_space_group) {
                        gemmi::Mat33 q = reindex;
                        if (commit_reindex)
                            q = reindex.multiply(commit_reindex->inverse());
                        twin_metric_subgroup = GroupInReindexedSetting(*sg_search.best_space_group, q,
                                                                       cand.centering);
                        if (sg_search.refused_by_twin_gate) {
                            twin_overruled_subgroup = twin_metric_subgroup;
                            twin_overruled_reason = sg_search.refused_reason;
                        }
                    }
                    sg_search = s2;
                    commit_reindex = reindex;
                    commit_cell = cand.conventional.GetUnitCell();
                    commit_lattice = end_msg.rotation_lattice->Multiply(reindex);
                    commit_lattice_type = LatticeMessage{ .centering = cand.centering,
                        .niggli_class = end_msg.rotation_lattice_type->niggli_class,
                        .crystal_system = cand.system };
                }
            };

            if (metric) {
                // The metric's own class, where no search has been given it yet. Where one has -
                // the centred-lattice test above reindexes into a metric candidate's cell and runs
                // the full search there - asking it again would only re-run the same question.
                //
                // DIFFERENT, not merely greater. asked_rotations is what the class in hand CLAIMS,
                // and a class can claim more rotations than the lattice carries: the character
                // table names a class from a Niggli-reduced cell on relative tolerances, so a cell
                // whose gamma is a degree and a half off 120 is named hexagonal while Le Page, which
                // measures each two-fold's obliquity, finds four rotations and a C-centred
                // orthorhombic cell. Asked only on ">" the comparison was then 4 against 12 and the
                // ask stayed silent - so the crystal was searched under a holohedry its own lattice
                // does not have, every operator of it was refused, and it fell to a subgroup, with
                // the one mechanism built to rescue that disarmed by the over-call it exists to
                // correct. Where the metric's group is not the group the class in hand names, the
                // metric's own cell has not been asked about, whichever of the two is larger.
                // Asking cannot demote: ask_metric_lattice adopts only on a STRICTLY higher point
                // group, so an ask against a lower metric class costs one search and nothing else.
                if (static_cast<size_t>(metric->n_operators) != asked_rotations)
                    ask_metric_lattice(*metric, false);

                // That question is all-or-nothing, and it is asked at the TOP of the metric
                // hierarchy: where the truth is an INTERMEDIATE class the answer is correctly "no",
                // and the class in between is never asked about, because it is not expressible in
                // the metric cell's basis. Measured on a pseudo-hexagonal monoclinic indexing whose
                // metric group is hexagonal: three of its twelve operators close into 222 and
                // correlate at 0.60 against 0.02 for the rest, and the conventional cell of that
                // orthorhombic sub-lattice is the C-centred one the crystal is actually described on.
                //
                // So ask once more, on the sub-lattice the intensities themselves pick out: score
                // every two-fold the metric offers against the P1 merge and keep only those that
                // correlate, then let Le Page close what survives into a lattice. Nothing here
                // decides a space group - it decides which lattice gets ASKED about, and the ask is
                // the same call with the same gates as above. The number to beat here is what the
                // intensities have CONFIRMED (the adopted point group's order), not what some
                // search was allowed to enumerate: an enumeration that reached the metric's class
                // and refused it says nothing about the classes below it.
                if (static_cast<size_t>(metric->n_operators) > sg_search.point_group_order) {
                    // The two-folds are offered in the basis of the lattice handed to LePageLattice,
                    // which is the PRIMITIVE one; sm.merged is indexed on the lattice the run
                    // adopted. With a_prim[i] = sum_j P[i][j] a_idx[j] (CrystalLattice::Multiply
                    // combines basis rows) Miller indices map h_prim = P h_idx, so an operator's
                    // Miller-index matrix carries back as M_idx = P^-1 M_prim P. P is the identity
                    // for a primitive adopted lattice.
                    gemmi::Mat33 to_primitive;
                    if (end_msg.rotation_lattice_type->centering != 'P')
                        to_primitive = gemmi::rot_as_mat33(
                                gemmi::centred_to_primitive(end_msg.rotation_lattice_type->centering)).transpose();
                    const gemmi::Mat33 from_primitive = to_primitive.inverse();
                    // An operator counts as real on the same bound Stage A calls one present at -
                    // SearchSpaceGroupOptions::min_operator_cc, applied by OperatorCorrelation over
                    // the same reflection population - AND on the R contrast every promotion's added
                    // operators are held to (SearchSpaceGroupOptions::min_operator_r_contrast,
                    // against the same two ends the search above measured), so nothing new is
                    // calibrated here. The correlation alone cannot tell a pseudo-symmetric
                    // structure's near-operators from real ones: measured on a pseudo-cubic
                    // tetragonal crystal, two of the false cubic two-folds correlate at 0.31-0.33 and
                    // pass it, LePage closes them with the genuine ones into the whole cubic metric,
                    // and the tetragonal class between the two is never asked about. Their R reads
                    // 0.39 against 0.013 for the genuine operators and 0.49 for unrelated
                    // reflections - a contrast of 0.2 against the genuine operators' 1.0.
                    const double r_random = sg_search.random_pairing_r;
                    const double r_best = sg_search.global_best_operator_r;
                    // Read only where the search itself reads it: a best operator close to the
                    // random end leaves no scale to measure on (max_reference_over_random).
                    const bool contrast_known = std::isfinite(r_random) && std::isfinite(r_best)
                                                && r_best <= sg_opts.max_reference_over_random * r_random;
                    const OperatorScorer operator_correlation(sm.merged, sg_opts);
                    const auto keep_operator = [&](const gemmi::Mat33 &m_primitive) {
                        const gemmi::Mat33 m_indexed =
                                from_primitive.multiply(m_primitive).multiply(to_primitive);
                        const auto score = operator_correlation(m_indexed);
                        if (!score.has_value() || !score->present)
                            return false;
                        return !contrast_known
                               || (r_random - score->r_stat) / (r_random - r_best) >= sg_opts.min_operator_r_contrast;
                    };
                    const auto sub = LePageLattice(primitive, LATTICE_MAX_OBLIQUITY_DEG, keep_operator);
                    if (sub && static_cast<size_t>(sub->n_operators) > sg_search.point_group_order
                            && sub->n_operators < metric->n_operators)
                        ask_metric_lattice(*sub, true);
                }
            }
        }

        // A DOUBLED DESCRIPTION of a primitive lattice. gemmi states every setting as a change of
        // basis from its reference one, and where that change has determinant < 1 the setting names
        // a cell of 1/det times the reference volume. In the monoclinic family exactly two settings
        // have it - C 1 1 2 and C 1 1 2_1 - and the reason is physical: with unique axis c the
        // C-centring vector (1/2,1/2,0) has no component along c, lies wholly in the oblique a-b
        // plane and reduces away, which is why the genuine c-unique centred settings are A/B/I 1 1 2.
        // (The centred settings of P1, and the C/F settings of the tetragonal groups, are the same
        // thing.) Such a group is never a distinct Bravais centring; it is a primitive lattice
        // written on twice the cell.
        //
        // It wins because the candidate table is scored ON the doubled cell, where half the
        // reflection positions are not reciprocal-lattice points at all and are absent BY
        // CONSTRUCTION, so the centred candidate collects a centring evidence that is tautological.
        // Refusing to enumerate those settings was measured and is worse, not better: the
        // volume-preserving alternative in the same table keeps the by-construction absences as real
        // observations and merges no better than P1. What the centred candidate gets RIGHT is
        // discarding them.
        //
        // So take the win as a SIGNAL rather than as the answer. Halve the cell, put the lattice back
        // in the primitive setting of the group's own crystal system, carry the reflections across -
        // the by-construction absences map to non-integral indices and are dropped, which is exactly
        // what the centred candidate was doing, so nothing that was merging is lost - and re-run the
        // search there. The enumeration is untouched, so no candidate that JUDGES another moves and
        // no chi2 reference changes; the doubled setting still wins its own table, and only the cell
        // its answer is expressed on is corrected.
        //
        // P 1 is the same case without the signal. The table has no centred setting of it, so on a
        // centred lattice whose intensities carry no symmetry it wins on the centred cell itself and
        // keeps the positions the centring adds as observations - measured, <I/sigma> 0.28 on them
        // against 7.0 on the lattice's own nodes, half the merge noise. The lattice's centring stands
        // in for the group's there.
        const char indexed_centring = end_msg.rotation_lattice_type.has_value()
                                      ? end_msg.rotation_lattice_type->centering : 'P';
        const bool triclinic_on_centred = sg_search.best_space_group.has_value()
                && sg_search.best_space_group->crystal_system() == gemmi::CrystalSystem::Triclinic
                && indexed_centring != 'P';
        // A cell given with -C fixes the lattice, so the cell is never re-expressed on another one.
        if (!commit_reindex && sg_search.best_space_group.has_value()
            && !experiment_.GetIndexingSettings().GetFixedLatticeSystem()
            && (sg_search.best_space_group->number > 1 || triclinic_on_centred)
            && end_msg.rotation_lattice.has_value() && end_msg.rotation_lattice_type.has_value()) {
            const gemmi::SpaceGroup won = *sg_search.best_space_group;
            constexpr double den3 = static_cast<double>(gemmi::Op::DEN) * gemmi::Op::DEN * gemmi::Op::DEN;
            const double det = triclinic_on_centred
                               ? 1.0 / (indexed_centring == 'F' ? 4 : indexed_centring == 'R' ? 3 : 2)
                               : won.basisop().det_rot() / den3;
            const char centring = triclinic_on_centred ? indexed_centring : won.centring_type();
            const int multiple = static_cast<int>(std::lround(1.0 / det));   // 2 for C 1 1 2_1, 4 for F 1
            if (det < 0.99 && multiple >= 2 && multiple <= 4) {
                // Reduce, then classify. The character table is reached through a Niggli reduction
                // that takes whatever it is handed to be primitive, so the centred conventional cell
                // has to be brought to its primitive one FIRST - asked on the doubled cell the same
                // call answers with the same volume, merely permuted. Ask for the group's own system
                // in 'P': the metric of a reducible lattice supports the doubled centred description
                // too (that is how it got here), and an unrestricted search would hand it straight
                // back.
                const auto cand = LatticeSearchForClass(
                        end_msg.rotation_lattice->ToPrimitive(centring),
                        won.crystal_system(), 'P');
                // Change of basis from the doubled conventional setting straight to the reduced one,
                // P[i][j] = conv_real[i] . doubled_reciprocal[j], as everywhere else here - except
                // that its entries are multiples of 1/multiple rather than integers, which is the
                // whole point of it.
                gemmi::Mat33 reduce;
                double reduce_res = 1.0;
                if (cand) {
                    const Coord cv[3] = {cand->conventional.Vec0(), cand->conventional.Vec1(),
                                         cand->conventional.Vec2()};
                    const Coord rs[3] = {end_msg.rotation_lattice->Astar(), end_msg.rotation_lattice->Bstar(),
                                         end_msg.rotation_lattice->Cstar()};
                    reduce_res = 0.0;
                    for (int i = 0; i < 3; ++i)
                        for (int j = 0; j < 3; ++j) {
                            const double v = cv[i] * rs[j];
                            reduce.a[i][j] = std::round(v * multiple) / multiple;
                            reduce_res = std::max(reduce_res, std::fabs(v - reduce.a[i][j]));
                        }
                }
                // hkl across the same change of basis. A reflection whose image is not integral is
                // not a reciprocal-lattice point of the reduced cell - it is one of the positions the
                // doubled description invented - and it is dropped rather than reindexed.
                const auto reduce_hkl = [&reduce](auto &r) {
                    const double h = r.h, k = r.k, l = r.l;
                    const double n[3] = {reduce.a[0][0]*h + reduce.a[0][1]*k + reduce.a[0][2]*l,
                                         reduce.a[1][0]*h + reduce.a[1][1]*k + reduce.a[1][2]*l,
                                         reduce.a[2][0]*h + reduce.a[2][1]*k + reduce.a[2][2]*l};
                    for (const double x : n)
                        if (std::fabs(x - std::round(x)) > 1e-3)
                            return false;
                    r.h = static_cast<int32_t>(std::lround(n[0]));
                    r.k = static_cast<int32_t>(std::lround(n[1]));
                    r.l = static_cast<int32_t>(std::lround(n[2]));
                    return true;
                };
                if (!cand || reduce_res >= 0.05) {
                    logger.Warning("{} describes a cell of {}x the volume its reference setting does - "
                                   "the lattice is a doubled description of a primitive one - but it "
                                   "could not be reduced ({}). Keeping the doubled cell.",
                                   won.short_name(), multiple,
                                   cand ? "the change of basis is not exact" : "no primitive character fits");
                } else {
                    std::vector<MergedReflection> merged_p;
                    merged_p.reserve(sm.merged.size());
                    for (auto m : sm.merged)
                        if (reduce_hkl(m))
                            merged_p.push_back(m);
                    SearchSpaceGroupOptions o2 = sg_opts;
                    o2.lattice_system = cand->system;
                    o2.lattice_centring = cand->centering;
                    o2.cell = gemmi::UnitCell(cand->conventional.GetUnitCell());
                    const auto s2 = SearchSpaceGroup(merged_p, o2);
                    // Only ever a re-expression: the reduced cell has to support the same symmetry
                    // the doubled one found, in the primitive setting the reduction produced.
                    // Anything less and the doubled answer stands - it is the one that merges.
                    const bool holds = s2.best_space_group.has_value()
                                       && s2.point_group_order >= sg_search.point_group_order
                                       && s2.best_space_group->centring_type() == cand->centering;
                    if (!holds) {
                        logger.Warning("{} describes a cell of {}x the volume its reference setting "
                                       "does, but the reduced primitive cell does not carry the same "
                                       "symmetry ({}, order {} against {}). Keeping the doubled cell.",
                                       won.short_name(), multiple,
                                       s2.best_space_group ? s2.best_space_group->short_name() : "nothing",
                                       s2.point_group_order, sg_search.point_group_order);
                    } else {
                        for (auto &io : indexer->GetIntegrationOutcome()) {
                            io.latt = io.latt.Multiply(reduce);
                            const auto keep_nodes = [&](auto &reflections) {
                                std::decay_t<decltype(reflections)> kept;
                                kept.reserve(reflections.size());
                                for (auto r : reflections)
                                    if (reduce_hkl(r))
                                        kept.push_back(r);
                                reflections = std::move(kept);
                            };
                            keep_nodes(io.reflections);
                            keep_nodes(io.stills);
                        }
                        const size_t dropped = sm.merged.size() - merged_p.size();
                        result.consensus_cell = cand->conventional.GetUnitCell();
                        result.consensus_centering = cand->centering;
                        end_msg.unit_cell = result.consensus_cell;
                        end_msg.rotation_lattice = end_msg.rotation_lattice->Multiply(reduce);
                        end_msg.rotation_lattice_type = LatticeMessage{ .centering = cand->centering,
                            .niggli_class = cand->niggli_class, .crystal_system = cand->system };
                        sg_search = s2;
                        if (rsm) {
                            remake_engine();
                            spec_same_ingest = false;
                        }
                        const auto &uc = *result.consensus_cell;
                        logger.Info("{} names a cell of {}x the volume of its reference setting: the "
                                    "lattice is a doubled description of a primitive one, and {} of "
                                    "{} merged reflections were positions the doubled cell invented. "
                                    "Reduced to a={:.3f} b={:.3f} c={:.3f} alpha={:.2f} beta={:.2f} "
                                    "gamma={:.2f} and searched again there: {}",
                                    won.short_name(), multiple, dropped, sm.merged.size(),
                                    uc.a, uc.b, uc.c, uc.alpha, uc.beta, uc.gamma,
                                    s2.best_space_group->short_name());
                        // The reduction halves the cell, so its change of basis is not integral and
                        // end_msg.reindex_matrix (int32) cannot carry it. The per-image reflections
                        // already written to the _process.h5 therefore stay in the doubled setting.
                        logger.Warning("The per-image reflections in the process file are in the "
                                       "doubled setting the run integrated in; the cell, the merged "
                                       "reflections and the space group are in the reduced one. The "
                                       "change of basis between them is not integral, so it is not "
                                       "recorded in the file.");
                    }
                }
            }
        }

        // The centre of symmetry of a glide group. Where the absences settle it - no group of the
        // other kind predicts them (P2_1/c, Pbca; I-42d) - it is settled. Where a group with the same
        // absences and the other answer exists (C2/c and Cc), the centrosymmetric one is written by
        // default - a missed centre is the common error in small-molecule space-group assignment, not
        // a spurious one - and gives way after the merge below only when the intensity distribution
        // reads acentric on all three statistics AND the lattice rules twinning out, because a twinned
        // centrosymmetric crystal reads exactly like an untwinned acentric one.
        std::optional<gemmi::SpaceGroup> centre_partner;
        if (sg_search.best_space_group.has_value() && !sg_search.best_space_group->is_sohncke()) {
            const gemmi::SpaceGroup written = *sg_search.best_space_group;
            for (const auto &c : sg_search.candidates)
                if (c.selected && c.space_group.xhm() == written.xhm())
                    for (const auto &t : c.same_absences)
                        if (!centre_partner && t.is_centrosymmetric() != written.is_centrosymmetric())
                            centre_partner = t;
            if (census_future.valid()) {
                TimingMark census_mark(logger, "leftover-lattice census wait (centre partner)");
                result.leftover_lattices = census_future.get();
            }
            if (result.consensus_cell.has_value() && result.leftover_lattices.has_value()) {
                const auto &uc = *result.consensus_cell;
                const gemmi::UnitCell gc(uc.a, uc.b, uc.c, uc.alpha, uc.beta, uc.gamma);
                size_t laue_rotations = 0;
                for (const auto &op : written.operations().sym_ops)
                    if (op.det_rot() > 0)
                        ++laue_rotations;
                if (!written.is_centrosymmetric())
                    laue_rotations *= 2;   // a group without a centre holds half its Laue class's rotations
                result.centre_twinning_excluded =
                    gemmi::find_lattice_symmetry(gc, written.centring_type(), LATTICE_MAX_OBLIQUITY_DEG)
                            .sym_ops.size() == laue_rotations
                    && std::none_of(result.leftover_lattices->lattices.begin(),
                                    result.leftover_lattices->lattices.end(), [](const LeftoverLattice &l) {
                                        return l.kind == LeftoverLatticeKind::TwinDomain;
                                    });
            }
            if (!centre_partner)
                result.space_group_centre = written.is_centrosymmetric() ? "IMPLIED_BY_ABSENCES"
                                                                          : "ABSENT_BY_ABSENCES";
            else
                result.space_group_centre = "NOT_DETERMINED";
        }

        // Adopt the determined space group and re-scale/merge in it, so scaling uses symmetry
        // equivalents and the statistics come out in the right symmetry. P1 stands when nothing
        // is determined - and it has to stand as a MERGE of its own, not as whatever `sm` happens
        // to hold: everything merged up to here was a search merge, which drops the ice rings and
        // (on the Lorentz-filtered arm) most of the observations with them, is never resolution-cut
        // and fits no correction surfaces, because its intensities exist only to be searched.
        //
        // The P1 fallback is a belt, not a brace. SearchSpaceGroup cannot hand back an unset group
        // for a merge that has any reflections in it: finding no symmetry at all leaves it on the
        // identity point group, whose representative IS P1, and it returns that; finding a point
        // group but no screw or centering leaves the primitive symmorphic candidate, which has no
        // predicted absences to be inconsistent with and is therefore always eligible; and an empty
        // merge never reaches the search, because both merge engines throw on the resolution range
        // before returning one. So the fallback buys nothing today - what it buys is that the
        // promise above is kept HERE, rather than resting on eligibility gates in another file that
        // a later change could tighten without anyone noticing what else was leaning on them.
        {
            gemmi::SpaceGroup sg = sg_search.best_space_group.value_or(gemmi::get_spacegroup_p1());
            // xhm(), not short_name(): the search can now return a non-reference setting, and
            // short_name() cannot tell P 1 2 1 from P 1 1 2.
            logger.Info("Adopting space group {} (number {})", sg.xhm(), sg.number);
            Note(fmt::format("space group {} (No. {})", sg.xhm(), sg.number));
            // A GLIDE plane was confirmed, so the adopted group is not a Sohncke one. Say both:
            // a crystal built from L-amino acids is chiral and cannot have a glide plane, so this
            // is a statement that the sample is not a protein - and a reader who knows it IS one
            // has to be able to see the Sohncke group the same run would otherwise have reported,
            // without processing the images again. Both, always, is what the two fields are for.
            if (sg_search.glide_space_group.has_value()) {
                std::string zones;
                for (const auto &z : sg_search.glide_zones)
                    zones += fmt::format("{}{} ({} absences at {:.2g} of the rest of their plane)",
                                         zones.empty() ? "" : ", ", z.label, z.n_absent, z.mean_u);
                const std::string msg = fmt::format(
                    "Glide plane(s) confirmed from zonal absences - {}. The group is {}, which is "
                    "NOT a Sohncke group: a crystal of chiral molecules (any protein) cannot have "
                    "a glide plane, so this says the sample is not one. The best Sohncke group for "
                    "the same data is {} - re-run with -S {} to process in it.",
                    zones, sg.xhm(),
                    sg_search.sohncke_space_group.has_value()
                        ? sg_search.sohncke_space_group->xhm() : std::string("none"),
                    sg_search.sohncke_space_group.has_value()
                        ? sg_search.sohncke_space_group->xhm() : std::string("P 1"));
                logger.Info("{}", msg);
                stats_text << "  " << msg << "\n\n";
            }
            // An axis whose screw these data never tested. The group just adopted is then the
            // member of a set that claims no screw, picked by convention because a reflection
            // file must name one group - and a line saying only "Adopting space group P 6" reads
            // as a determination. Say which axis is open and why, here, where the adoption is.
            if (!sg_search.undetermined_screws.empty()) {
                std::string axes, why;
                for (const auto &u : sg_search.undetermined_screws) {
                    axes += (axes.empty() ? "" : ", ") + std::string(1, u.axis);
                    why += fmt::format(
                            "{}the {} row {}", why.empty() ? "" : "; ", u.row_label,
                            u.n_observed == 0
                                ? std::string("holds no reflections in this merge at all - it was "
                                              "never recorded")
                            : u.n_control == 0
                                ? fmt::format("holds {} reflection(s) but no control class to "
                                              "judge them against", u.n_observed)
                                : fmt::format("does not separate the candidates ({} absent, {} "
                                              "control)", u.n_absent, u.n_control));
                }
                std::string alts;
                for (const auto &alt : sg_search.alternatives)
                    alts += " or " + alt.xhm();
                const std::string msg = fmt::format(
                        "The screw along {} is UNDETERMINED: {}. These data say {}{} and nothing "
                        "here chooses between them; {} is written because a reflection file must "
                        "carry one group. To settle it, record the missing row.",
                        axes, why, sg.xhm(), alts, sg.xhm());
                logger.Warning("{}", msg);
                stats_text << "  " << msg << "\n\n";
            }
            // The group has to be able to DESCRIBE the cell it is adopted on, and where the
            // promotion was made HERE it cannot. A two-fold the intensities confirm is one the spot
            // positions never offered - the Bravais class is decided on the unrefined indexing
            // candidate, and the free refinement can walk into a class afterwards - so no fit under
            // this group's constraint has ever been run, and what goes to the report, the master
            // file and the MTZ is the free fit's metric re-expressed in the group's setting: a
            // C 1 2 1 whose alpha is 88.5, which no monoclinic refinement could have produced. Ask
            // the spots what cell the constraint supports; where they refuse it, report the metric
            // the group fixes rather than one it cannot describe. A lattice already refined under
            // this class leaves only float noise behind and is left alone, which is what the bound
            // tests - so a de-novo run whose indexing found the class behaves exactly as it did.
            {
                std::optional<CrystalLattice> &adopted =
                        commit_reindex ? commit_lattice : end_msg.rotation_lattice;
                // The band between the two bounds is where the cell is merely UNCONSTRAINED. Above
                // the upper one it is the wrong cell for this group - the axes permuted, the fold
                // running along an axis the group does not put it on - and nothing here can repair
                // that: a constrained refit has no cell to find and the metric projection would
                // manufacture one, turning a visible mismatch into a plausible-looking lie. That
                // case is refused where the group comes in (MAX_METRIC_VIOLATION), and is left
                // exactly as it is here.
                const double violation = adopted.has_value()
                        ? MetricViolation(adopted->GetUnitCell(), sg) : 0.0;
                if (adopted.has_value() && violation > MAX_CONSTRAINED_METRIC_NOISE
                    && violation <= MAX_METRIC_VIOLATION) {
                    const UnitCell before = adopted->GetUnitCell();
                    const auto refit = indexer->RefineRotationLatticeConstrained(*adopted,
                                                                                 sg.crystal_system());
                    // A refit is usable only when the constraint it was written in is the one this
                    // group needs: XtalResidual parameterises monoclinic with the unique axis along
                    // b, and the search can adopt a group that puts it elsewhere (C 1 1 2), whose
                    // metric such a fit does not satisfy. Ask the group, rather than enumerate the
                    // settings - a fit made in the right constraint lands at float noise.
                    const bool fits_group = refit.has_value()
                            && MetricViolation(refit->lattice.GetUnitCell(), sg)
                               <= MAX_CONSTRAINED_METRIC_NOISE;
                    // ...and the spots have to keep it. Half is the bar the indexer's own
                    // pseudo-symmetry guard uses for this very comparison: a constrained cell that
                    // indexes half of what the free one did is not describing these images, and the
                    // metric and the intensities are then saying different things - which is a
                    // geometry error to go and find, not a cell to report.
                    const bool spots_keep_it = refit.has_value()
                            && refit->indexed_fraction > 0.5f * refit->indexed_fraction_before;
                    if (fits_group && spots_keep_it) {
                        *adopted = refit->lattice;
                        const UnitCell uc = adopted->GetUnitCell();
                        logger.Info("{} was adopted on a cell no fit under it had produced (the "
                                    "promotion was made after integration, on the freely refined "
                                    "metric). Re-refined under the constraint: a={:.3f} b={:.3f} "
                                    "c={:.3f} alpha={:.2f} beta={:.2f} gamma={:.2f}, from a={:.3f} "
                                    "b={:.3f} c={:.3f} alpha={:.2f} beta={:.2f} gamma={:.2f} - it "
                                    "indexes {:.1f} % of the accumulated spots against {:.1f} % for "
                                    "the free cell.",
                                    sg.xhm(), uc.a, uc.b, uc.c, uc.alpha, uc.beta, uc.gamma,
                                    before.a, before.b, before.c, before.alpha, before.beta,
                                    before.gamma, 100.0 * refit->indexed_fraction,
                                    100.0 * refit->indexed_fraction_before);
                    } else {
                        *adopted = SymmetrizeMetric(*adopted, sg);
                        const UnitCell uc = adopted->GetUnitCell();
                        const std::string msg = fmt::format(
                            "The cell {} was adopted on is one that group cannot describe - "
                            "a={:.3f} b={:.3f} c={:.3f} alpha={:.2f} beta={:.2f} gamma={:.2f}, "
                            "refined FREE, because the symmetry was confirmed from the intensities "
                            "after integration and no constrained fit had produced this lattice. {} "
                            "The reported cell is the nearest metric the group fixes (alpha={:.2f} "
                            "beta={:.2f} gamma={:.2f}); the reflections are unchanged. A deviation "
                            "this size is not refinement noise - the geometry the images were "
                            "integrated at is the place to look.",
                            sg.xhm(), before.a, before.b, before.c, before.alpha, before.beta,
                            before.gamma,
                            refit.has_value()
                                ? (fits_group
                                   ? fmt::format("Re-refining under the constraint indexes {:.1f} % "
                                                 "of the accumulated spots against {:.1f} % free, so "
                                                 "it was refused.",
                                                 100.0 * refit->indexed_fraction,
                                                 100.0 * refit->indexed_fraction_before)
                                   : "The constrained refinement is not written in this group's "
                                     "setting, so it could not be asked.")
                                : "There was no rotation spot cloud to re-refine against.",
                            uc.alpha, uc.beta, uc.gamma);
                        logger.Warning("{}", msg);
                        stats_text << "  !! " << msg << "\n\n";
                    }
                    // Carry the corrected lattice into the cell that is reported and merged on.
                    // Where a reindex is pending the block below does that and re-ingests; where
                    // there is none, this is the only place it happens.
                    if (commit_reindex) {
                        commit_cell = adopted->GetUnitCell();
                    } else {
                        result.consensus_cell = adopted->GetUnitCell();
                        end_msg.unit_cell = result.consensus_cell;
                        if (rsm) {
                            remake_engine();
                            spec_same_ingest = false;
                        }
                    }
                }
            }

            // A reindex is committed only when the intensity re-test confirmed a higher symmetry in a
            // centred setting: bring the integrated reflections + cell into that setting and re-ingest
            // the rotation merge, so the final scaling/merging folds the equivalents correctly.
            if (commit_reindex) {
                for (auto &io : indexer->GetIntegrationOutcome()) {
                    io.latt = io.latt.Multiply(*commit_reindex);
                    io.ForEachReflection([&](auto &r) { reindex_hkl(r, *commit_reindex); });
                }
                spec_same_ingest = false;
                result.consensus_cell = commit_cell;
                result.consensus_centering = commit_lattice_type->centering;
                end_msg.unit_cell = commit_cell;
                // Keep the lattice metadata (hence the master-file UB matrix and indexed-lattice
                // vectors) in the same conventional setting as the cell, reflections and space group.
                end_msg.rotation_lattice = commit_lattice;
                end_msg.rotation_lattice_type = commit_lattice_type;
                record_reindex(*commit_reindex);
                if (rsm) {
                    remake_engine();
                    spec_same_ingest = false;
                }
            }
            experiment_.SetSpaceGroup(sg);
            end_msg.space_group_name = sg.xhm();
            end_msg.space_group_number = static_cast<uint64_t>(sg.number);
            result.space_group = sg;
            decisions_mark.Stop();
            phase("Re-scaling in space group " + sg.short_name());
            // The merge made ahead in this group on this ingest is taken, with its per-frame scales and its
            // partial-scaling choice, which the merges after it keep as they would on this engine. The others
            // are left to end on their own (merges_ahead reaps them when the step is over): one started at the
            // first arm's answer is still merging here, and waiting for it put the whole of it on the critical
            // path - 0.9 s of a 2.8 s step on a four-card server.
            std::optional<MergeAhead::Made> ahead;
            bool ahead_light = false;
            WidthsAhead widths_ahead;
            for (MergeAhead &m : merges_ahead) {
                if (!spec_same_ingest || std::strcmp(m.group.hall, sg.hall) != 0) {
                    m.widths_wanted = false;
                    logger.Debug("Final merge ahead: made in {}, the run adopts {}{} - not taken", m.group.xhm(),
                                 sg.xhm(), spec_same_ingest ? "" : " on a new ingest");
                    continue;
                }
                TimingMark mark(logger, "merge " + sg.short_name() + " (made ahead, wait)");
                try {
                    ahead = m.ahead.get();
                } catch (const std::exception &e) {
                    logger.Warning("The final merge made ahead failed ({}); it is made again", e.what());
                }
                mark.Stop();
                m.log.ReplayInto(logger);
                for (Logger &l : m.width_logs)
                    l.ReplayInto(logger);
                // A copy takes nothing out of the data (RotationScaleMerge::TakenOut): where its merge removed a
                // stretch whole that this engine still holds, the merge is made again here, which does.
                if (ahead && !ahead->merge.statistics.sweep_quality.removed_stretches.empty()
                    && rsm->GetTakenOut().frames.empty()) {
                    logger.Debug("Final merge ahead: removed a stretch whole, which the engine takes out - not taken");
                    ahead.reset();
                }
                if (ahead && m.light) {
                    ahead_light = true;
                    rsm->TakeScalePartialsChoice(*m.rsm);
                    // The widths merged ahead are merge_widths' merges unless the single width's would have taken
                    // stretches out of the data or decided the flagged ones, which only this engine does.
                    if (!ahead->widths.empty() && rsm->WouldTakeOut(*m.rsm, *ahead->widths[0]))
                        logger.Debug("Rocking widths merged ahead: the single width's merge takes stretches out of "
                                     "the data - merged again here");
                    else if (!ahead->widths.empty()) {
                        widths_ahead.merge = std::move(ahead->widths);
                        widths_ahead.engine.resize(widths_ahead.merge.size());
                        widths_ahead.engine[0] = std::move(m.rsm);
                        for (size_t w = 1, c = 0; w < widths_ahead.merge.size(); ++w)
                            if (widths_ahead.merge[w])
                                widths_ahead.engine[w] = std::move(m.width_copies[c++]);
                    }
                } else if (ahead) {
                    m.rsm->WriteBackPerFrameScale();
                    rsm->TakeScalePartialsChoice(*m.rsm);
                }
                m.rsm.reset();
                m.width_copies.clear();
            }
            ScaleMergeResult adopted;
            if (widths_at_adoption()) {
                // The answer's merge is the rocking widths' winner, each width merged as the widths were merged
                // after the answer's merge before: at a resolution, cut there. That resolution is a light merge's
                // (RotationScaleMerge::SetLight), whose CC1/2 fall-off is the one the corrections leave nearly as
                // it is - not an uncut answer merge with every correction, made only to be thrown away. The light
                // merge also makes the per-frame scale choice, before the copies the widths are merged on are
                // taken, so every width merges with the same choice wherever it is merged.
                std::optional<RotationScaleMerge::Result> light;
                if (ahead && ahead_light) {
                    light = std::move(ahead->merge);
                } else {
                    TimingMark light_mark(logger, "merge " + sg.short_name() + " (light, for the resolution)");
                    rsm->SetLight(true);
                    rsm->SetExportScaledFulls(false);
                    light = rsm->Run(/*for_search=*/false, /*full_stats=*/true,
                                     /*measure_cc_before_corrections=*/false, &sg);
                    rsm->SetLight(false);
                }
                logger.Info("Rocking widths merged at {:.2f} A, the light merge's resolution",
                            light->statistics.overall.d_min);
                // Where the data are judged to reach, as the uncut merge reported it: the widths' merges are cut.
                result.resolution_fit_A = light->resolution_fit_A;
                result.resolution_fit_plain_A = light->resolution_fit_plain_A;
                result.resolution_cut_plain_A = light->resolution_cut_plain_A;
                auto merge = merge_widths(light->statistics.overall.d_min, true,
                                          widths_ahead.engine.empty() ? nullptr : &widths_ahead);
                widths_ahead = {};
                widths_merged = merge.has_value();
                adopted = merge ? std::move(*merge) : scale_and_merge(sg.short_name(), false);
                ahead.reset();
            } else if (ahead) {
                logger.Info("Final merge: made ahead in {}", sg.xhm());
                adopted = take_merge(sg.short_name(), false, std::move(ahead->merge));
            } else {
                adopted = scale_and_merge(sg.short_name(), false);
            }
            TimingMark pre_promotion_mark(logger, "pre-promotion analyses wait");
            join_pre_promotion();
            pre_promotion_mark.Stop();
            sm = std::move(adopted);

            // The intensity statistics for the centre, on this merge - the full one, resolution-cut and
            // corrected, in the adopted group. Read on every run and reported, Sohncke groups included,
            // so a chiral small molecule's reader sees them too; they decide only between a glide
            // group and its partner with the same absences (see above).
            {
                TimingMark centre_mark(logger, "centre-of-symmetry statistics");
                result.centre_statistics = ahead ? ahead->centre : AnalyzeCentreOfSymmetry(sm.merged, sg, config_.nthreads);
            }
            if (centre_partner && sg.is_centrosymmetric() && result.centre_statistics->reads_acentric
                && result.centre_twinning_excluded) {
                logger.Info("Centre of symmetry: {} and {} predict the same absences; the intensity "
                            "distribution reads acentric (<|L|> f={:.2f}, <|E^2-1|> f={:.2f}, N(0.1) "
                            "f={:.2f}) and the lattice rules twinning out, so {} is written",
                            sg.xhm(), centre_partner->xhm(), result.centre_statistics->mean_abs_l.f,
                            result.centre_statistics->mean_abs_e2_minus_1.f,
                            result.centre_statistics->n_z_01.f, centre_partner->xhm());
                result.space_group_centre = "ABSENT_BY_STATISTICS";
                std::replace_if(sg_search.alternatives.begin(), sg_search.alternatives.end(),
                                [&](const gemmi::SpaceGroup &a) { return a.number == centre_partner->number; },
                                sg);
                sg = *centre_partner;
                sg_search.best_space_group = sg;
                sg_search.glide_space_group = sg;
                experiment_.SetSpaceGroup(sg);
                end_msg.space_group_name = sg.xhm();
                end_msg.space_group_number = static_cast<uint64_t>(sg.number);
                result.space_group = sg;
                sm = scale_and_merge(sg.short_name(), false);
            }

            // A promotion the operator correlations CONFIRMED and Stage A then refused, put to
            // the merge. Every gate that can refuse one is a ratio against another operator or
            // against the noise floor, and both references are properties of how the crystal was
            // mounted rather than of its symmetry: a 2-fold within a degree of the spindle
            // records its mates on the same detector pixel half a turn later, carries no
            // geometry-dependent systematic at all, and by being that clean makes every other
            // operator look bad; and the best-agreeing operator anywhere can be one of the
            // operators under test, which collapses the ratio on worse data and raises it on
            // better. So ask the data the question those ratios stand in for - merge under the
            // refused group and see whether the reflections it folds together agree.
            //
            // R_meas is multiplicity-corrected, so a merge that averaged non-equivalent
            // reflections has to inflate it, and the error model is refitted per merge, so ISa
            // says whether the extra multiplicity was bought with systematic disagreement. Over
            // six refused promotions the two signs separate completely: the genuine ones leave
            // both flat or better, the false ones inflate R_meas by 21-99% and drop ISa. CC1/2
            // and <I/sigma> do NOT separate them - both RISE on a false promotion too, which
            // gains multiplicity either way - so the rule is read on R_meas and ISa and nothing
            // else.
            //
            // Both arms are merged over the SAME resolution range, the one the adopted group's
            // own merge chose: left to pick their own cutoffs the two are not the same
            // measurement and the separation muddies to a couple of percent with the sign lost.
            // Rotation only - it is the rotation merge that can be re-cut between merges.
            if (rsm && sg_search.refused_point_group_representative.has_value()) {
                // Which group the comparison arm merges in. The point group is the refused one -
                // passed as its representative, because gemmi calls both P321 and P312 "32" - and
                // the absence classes are the adopted group's, because Stage B is asked for the
                // group on the adopted merge, where those classes are already empty. That is what
                // makes the two arms differ by the added ROTATIONS alone.
                SearchSpaceGroupOptions hi_opts = sg_opts;
                hi_opts.fixed_point_group = sg_search.refused_point_group_representative;
                hi_opts.merge_isa = result.error_model_isa;
                if (result.consensus_cell.has_value())
                    hi_opts.cell = gemmi::UnitCell(*result.consensus_cell);
                if (end_msg.rotation_lattice_type.has_value())
                    hi_opts.lattice_system = end_msg.rotation_lattice_type->crystal_system;
                auto hi_search = SearchSpaceGroup(sm.merged, hi_opts);
                // ...and its CENTRING is taken rather than read. The adopted group has already
                // removed its centring-absent class from this merge, so that class holds no data,
                // every candidate of the point group is equally consistent with it, and the
                // tie-break takes the lowest-numbered - which is the primitive one. Merging in
                // that would hand the higher arm the centring-absent reflections as if they were
                // data and lose the comparison on noise. Same move the metric-lattice ask makes.
                //
                // Its SCREWS are taken the same way, for the same reason: the adopted group's
                // screw-absent axial reflections are not in this merge either, so on those rows
                // the higher search has nothing to judge, its candidates tie, and the lowest-
                // numbered - the one claiming no screw - is named. Measured on a P4_2 2_1 2
                // crystal adopted as P2_1 2_1 2_1 and promoted by the twin-immune zone: all three
                // axial rows read "no control class" and P 4 2 2 was written. So among the
                // candidates the higher search cannot separate, the ones that drop an axial
                // absence the adopted group claims are dropped; the axial reflections the adopted
                // group left present are in this merge and stay the higher search's to decide.
                const gemmi::GroupOps lo_ops = sg.operations();
                const auto keeps_screws = [&](const gemmi::SpaceGroup &hi) {
                    const gemmi::GroupOps hi_ops = hi.operations();
                    for (int axis = 0; axis < 3; ++axis)
                        for (int n = 1; n <= 6; ++n) {
                            gemmi::Op::Miller hkl{{0, 0, 0}};
                            hkl[axis] = n;
                            if (lo_ops.is_systematically_absent(hkl) && !hi_ops.is_systematically_absent(hkl))
                                return false;
                        }
                    return true;
                };
                if (hi_search.best_space_group.has_value()) {
                    std::vector<gemmi::SpaceGroup> tied{*hi_search.best_space_group};
                    tied.insert(tied.end(), hi_search.alternatives.begin(), hi_search.alternatives.end());
                    const auto kept = std::find_if(tied.begin(), tied.end(), [&](const gemmi::SpaceGroup &c) {
                        return c.centring_type() == sg.centring_type() && keeps_screws(c);
                    });
                    if (kept != tied.end()) {
                        hi_search.best_space_group = *kept;
                        if (kept->is_sohncke())
                            hi_search.sohncke_space_group = *kept;
                        hi_search.alternatives.clear();
                        for (const auto &c : tied)
                            if (c.number != kept->number
                                && (c.centring_type() != sg.centring_type() || keeps_screws(c)))
                                hi_search.alternatives.push_back(c);
                        for (auto &c : hi_search.candidates)
                            if (c.selected && c.space_group.centring_type() == sg.centring_type())
                                c.selected = keeps_screws(c.space_group);
                        // A row the adopted group decided is not open, whatever this merge holds of it.
                        std::erase_if(hi_search.undetermined_screws, [&](const auto &u) {
                            return lo_ops.is_systematically_absent({{u.row[0], u.row[1], u.row[2]}});
                        });
                    }
                }
                std::optional<gemmi::SpaceGroup> hi_sg;
                if (hi_search.best_space_group.has_value()
                    && hi_search.best_space_group->centring_type() == sg.centring_type())
                    hi_sg = hi_search.best_space_group;
                else
                    for (const auto &alt : hi_search.alternatives)
                        if (alt.centring_type() == sg.centring_type()) { hi_sg = alt; break; }
                // A refusal is arbitrated by the twin-immune zone of the added operators
                // (TwinZoneVerdict) and the merge comparison below. A zone reading acentric lets the
                // refusal stand. A zone reading centric does not decide alone where the comparison
                // disagrees: that comparison reads R_meas and ISa of two merges whose per-frame
                // scales have settled, and the lower group, with the same scales fitted against fewer
                // equivalents, then agrees with itself the better of the two on a genuine promotion
                // as much as on a twin (measured: a genuine 2 -> 222 step reading R_meas 0.094 ->
                // 0.103, ISa 12.3 -> 10.9) - but a centric zone rules out a twin law, not a
                // pseudo-symmetry close to exact (a P2_1 crystal whose NCS 2-fold lies near a
                // crystallographic axis read its 222 zone at +42 nats, and R_meas 0.147 -> 0.219, ISa
                // 10.6 -> 5.5 under 222). The two hypotheses are then put to independent observations,
                // the half-sets of the merge under the refused group (below).
                // Read on the adopted group's own merge: the zone reflections are centric in the
                // refused group and acentric in the adopted one, so they are distinct reflections
                // of this merge, at full multiplicity and production scale - where the P1 search
                // merge of a weak crystal has no shell with signal enough to read a zone on.
                // The pseudo-translation is carried into the basis this merge is indexed on. It was
                // measured on the search merge, before the change of basis committed above re-indexed
                // the reflections, and the zone spends it assigning each reflection a phase class by
                // cos(2 pi h.u) - which is a phase class only if h and u share a basis. Left in the
                // old one it names classes at random and normalises the zone by noise, silently: the
                // numbers stay the size they were. The reindex is (h,k,l)_new = M (h,k,l)_old, so h.u
                // is preserved by u_new = (M^T)^-1 u_old - the ordinary transformation of a
                // real-space fractional coordinate. Where nothing was committed this is the identity.
                TranslationalNCSResult zone_tncs = pre_tncs;
                if (commit_reindex && zone_tncs.detected)
                    for (auto &v : zone_tncs.class_vectors) {
                        const gemmi::Vec3 u = commit_reindex->transpose().inverse().multiply(
                                gemmi::Vec3(v[0], v[1], v[2]));
                        v = {u.x - std::floor(u.x), u.y - std::floor(u.y), u.z - std::floor(u.z)};
                    }
                const int zone = hi_sg.has_value()
                                 ? TwinZoneVerdict(sm.merged, gemmi::UnitCell(*result.consensus_cell), hi_search,
                                                   sg_search, result, TranslationalNCSVectorForLTest(zone_tncs)) : 0;
                if (zone < 0) {
                    const std::string msg = fmt::format(
                            "Point group {} was refused ({}), and the twin-immune zone of its added "
                            "operators reads acentric: they relate unequal intensities on the very "
                            "reflections a twin law cannot touch, so the refusal stands and the "
                            "operator is recorded as a twin law. Keeping {}.",
                            sg_search.refused_point_group_hm, sg_search.refused_reason, sg.xhm());
                    logger.Info("{}", msg);
                    stats_text << "  " << msg << "\n\n";
                    sg_search.refused_reason += ", and its twin-immune zone reads acentric";
                    hi_sg.reset();
                }
                if (hi_sg.has_value()) {
                    // scale_and_merge reports the error model of whatever it merged, and the two
                    // comparison merges are not the run's answer, so it goes back if they lose.
                    const double em_isa = result.error_model_isa;
                    const double em_isa_asymptotic = result.error_model_isa_asymptotic;
                    const bool em_isa_resolved = result.error_model_isa_resolved;
                    const double em_a = result.error_model_a;
                    const double em_b = result.error_model_b;
                    const auto res_fit = result.resolution_fit_A;
                    const auto res_fit_plain = result.resolution_fit_plain_A;
                    const auto res_cut_plain = result.resolution_cut_plain_A;
                    const auto manual_d_min =
                            experiment_.GetScalingSettings().GetHighResolutionLimit_A();
                    phase("Merging under the refused point group "
                          + sg_search.refused_point_group_hm);
                    rsm->SetDMinLimit(sm.statistics.overall.d_min);
                    const auto low = scale_and_merge(sg.short_name() + ", pinned", false);
                    const double low_isa = result.error_model_isa;
                    experiment_.SetSpaceGroup(*hi_sg);
                    // Its scaled observations are what the half-set test below reads.
                    const auto high = scale_and_merge(hi_sg->short_name() + ", pinned", false, false, true);
                    const double high_isa = result.error_model_isa;
                    rsm->SetDMinLimit(manual_d_min);
                    const double low_r = low.statistics.overall.r_meas;
                    const double high_r = high.statistics.overall.r_meas;
                    const auto mult = [](const MergeStatisticsShell &o) {
                        return o.unique_reflections > 0
                               ? static_cast<double>(o.total_observations) / o.unique_reflections
                               : 0.0;
                    };
                    const std::string measured = fmt::format(
                            "R_meas {:.4f} -> {:.4f}, ISa {:.2f} -> {:.2f}, multiplicity {:.2f} "
                            "-> {:.2f}, both merged to {:.2f} A",
                            low_r, high_r, low_isa, high_isa, mult(low.statistics.overall),
                            mult(high.statistics.overall), sm.statistics.overall.d_min);
                    // Neither statistic may get worse. A NaN on either side answers "worse",
                    // which is the recoverable direction: the run keeps the group it already has.
                    const bool merge_agrees = high_r <= low_r && high_isa >= low_isa;
                    // Where the zone reads the added operators real and the merge comparison reads them worse,
                    // the two hypotheses are put to independent observations: the half-sets of the merge under
                    // the refused group (TestOperatorsOnHalfSets). Scaled in that group, every operator of it had
                    // the same chance to have the geometry of its mates corrected, so a genuine group reads its
                    // added operators like its own (a 622 crystal: own 0.09-0.20, added 0.07-0.15), and a
                    // pseudo-symmetry reads them far above, its true differences repeating in both halves (a P2_1
                    // crystal whose NCS 2-fold lies near a crystallographic axis: 0.39 on both added operators,
                    // 0.03 on its own 2_1). An operator of the group is a fair reference only where it lies no
                    // closer to the spindle than the operators it judges: the closer an axis to the spindle, the
                    // closer to the same pixel its mates are recorded, and the less error they share (a 2-fold
                    // 0.7 deg off the spindle read -0.07 beside genuine added operators at +0.06 and +0.07).
                    // Without such a reference the test reads nothing and the zone stands. Every added operator
                    // must read above every reference, three standard errors each: a pseudo-symmetry the halves
                    // cannot see (a 622 promotion of a 6 crystal read its true and its pseudo operators alike,
                    // 0.07-0.22) is left as the zone takes it.
                    std::string halves_text;
                    bool halves_unequal = false;
                    const auto gonio = experiment_.GetGoniometer();
                    if (zone > 0 && !merge_agrees && end_msg.rotation_lattice.has_value() && gonio.has_value()
                        && gonio->GetAxis().Length() > 0.0) {
                        std::vector<gemmi::Op> rotations;
                        for (const auto &op : hi_sg->operations().derive_symmorphic().sym_ops)
                            if (op.det_rot() > 0 && op.rot != gemmi::Op::identity().rot)
                                rotations.push_back(gemmi::Op{op.rot, {0, 0, 0}, 'x'});
                        const auto tests = TestOperatorsOnHalfSets(high.scaled_fulls, rotations);
                        const gemmi::GroupOps lo_rot = sg.operations();
                        double added_min = INFINITY, added_angle = INFINITY;
                        for (size_t i = 0; i < rotations.size(); ++i)
                            if (lo_rot.find_by_rotation(rotations[i].rot) == nullptr) {
                                const auto angle = AxisAngleToSpindle(rotations[i], *end_msg.rotation_lattice,
                                                                      gonio->GetAxis());
                                added_angle = std::min(added_angle, angle ? angle->first : 0.0);
                                // An added operator the halves could not read (NaN) leaves the test undecided.
                                added_min = std::isfinite(tests[i].repeat_fraction)
                                            ? std::min(added_min, tests[i].repeat_fraction - 3.0 * tests[i].standard_error)
                                            : -INFINITY;
                            }
                        double reference_max = -INFINITY;
                        for (size_t i = 0; i < rotations.size(); ++i) {
                            const bool own = lo_rot.find_by_rotation(rotations[i].rot) != nullptr;
                            const auto angle = AxisAngleToSpindle(rotations[i], *end_msg.rotation_lattice,
                                                                  gonio->GetAxis());
                            const bool reference = own && angle.has_value() && angle->first >= added_angle
                                                   && std::isfinite(tests[i].repeat_fraction);
                            if (reference)
                                reference_max = std::max(reference_max, tests[i].repeat_fraction
                                                                        + 3.0 * tests[i].standard_error);
                            halves_text += fmt::format("{}{} {} {:.3f} +- {:.3f} ({} pairs, {:.0f} deg off the spindle)",
                                                       halves_text.empty() ? "" : ", ", own
                                                       ? (reference ? "own" : "own, not a reference") : "added",
                                                       tests[i].op, tests[i].repeat_fraction, tests[i].standard_error,
                                                       tests[i].n_pairs, angle ? angle->first : 0.0);
                        }
                        halves_unequal = std::isfinite(reference_max) && added_min > reference_max;
                        logger.Info("Half-set test of {}'s operators on its own merge (repeat fraction of the "
                                    "difference across each): {} -> {}", hi_sg->xhm(), halves_text,
                                    !std::isfinite(reference_max) ? "no reference, undecided"
                                    : halves_unequal ? "the added operators relate unequal intensities"
                                    : "the added operators read as the group's own");
                    }
                    if (merge_agrees || (zone > 0 && !halves_unequal)) {
                        std::string msg;
                        if (merge_agrees)
                            msg = fmt::format(
                                "Point group {} was confirmed by the operator correlations and "
                                "then refused ({}), so both groups were merged and compared: {}. "
                                "Merging under it does not degrade the data, which folding "
                                "non-equivalent reflections together cannot manage, so {} is "
                                "adopted.",
                                sg_search.refused_point_group_hm, sg_search.refused_reason,
                                measured, hi_sg->xhm());
                        else {
                            msg = fmt::format(
                                "Point group {} was confirmed by the operator correlations and then "
                                "refused ({}), and merging under it reads worse ({}), but the twin-immune "
                                "zone of its added operators reads centric - a twin law cannot produce that "
                                "on the reflections it leaves untouched - so {} is adopted.",
                                sg_search.refused_point_group_hm, sg_search.refused_reason, measured,
                                hi_sg->xhm());
                            // The zone rules out a twin law, not a pseudo-symmetry: copies related by a rotation a
                            // degree or two off the added operator leave the zone just as centric. Measured on
                            // simulated crystals whose NCS lies 1.5 and 3 deg off a crystallographic 2-fold: H 2.5x
                            // and 2.8x the parent's, zones at +135 and +68 nats. The merge comparison read the
                            // promotion worse, so the user is told the group rests on the zone.
                            result.warnings.push_back(
                                {PathologyCode::SYMMETRY_AMBIGUITY,
                                 fmt::format("{} was adopted although its added operators failed a test of the "
                                             "merge ({}); the twin-immune zone rules out a twin law, but not a "
                                             "pseudo-symmetry close to exact, which reads the same. If the "
                                             "structure does not refine in {}, try {}",
                                             hi_sg->xhm(), sg_search.refused_reason, hi_sg->xhm(), sg.xhm())});
                        }
                        logger.Info("{}", msg);
                        stats_text << "  " << msg << "\n\n";
                        if (sg_search.refused_by_twin_gate) {
                            twin_overruled_subgroup = sg;
                            twin_overruled_reason = sg_search.refused_reason;
                        }
                        sg_search = hi_search;
                        // Leave the candidate it displaced among the alternatives, so the
                        // reported "or ..." list stays the set of groups the data cannot
                        // separate, each named once - as the metric-lattice ask does.
                        if (hi_search.best_space_group->number != hi_sg->number) {
                            sg_search.alternatives.push_back(*hi_search.best_space_group);
                            std::erase_if(sg_search.alternatives,
                                          [&](const gemmi::SpaceGroup &a) {
                                              return a.number == hi_sg->number;
                                          });
                        }
                        sg_search.best_space_group = *hi_sg;
                        result.space_group = *hi_sg;
                        end_msg.space_group_name = hi_sg->xhm();
                        end_msg.space_group_number = static_cast<uint64_t>(hi_sg->number);
                        promoted_point_group = true;
                        phase("Re-scaling in space group " + hi_sg->short_name());
                        sm = scale_and_merge(hi_sg->short_name(), false);
                    } else {
                        logger.Info("Point group {} was refused ({}), and merging under it "
                                    "agrees: {}. Keeping {}.", sg_search.refused_point_group_hm,
                                    sg_search.refused_reason, measured, sg.xhm());
                        sg_search.refused_reason +=
                                ", and merging under it makes the data worse (" + measured + ")";
                        if (zone > 0) {
                            const std::string msg = fmt::format(
                                    "The twin-immune zone of {}'s added operators reads centric, but on that "
                                    "group's own merge their differences repeat between the half-sets beyond "
                                    "any of its own operators' ({}): they relate unequal intensities - a "
                                    "pseudo-symmetry close to exact, which leaves the zone as centric as real "
                                    "symmetry does. Keeping {}.", sg_search.refused_point_group_hm, halves_text,
                                    sg.xhm());
                            logger.Info("{}", msg);
                            stats_text << "  " << msg << "\n\n";
                            sg_search.refused_reason += ", and its half-sets differ across the added operators";
                            result.twin_zone_decision += "; but the half-sets differ across the added operators "
                                                         "beyond the group's own (" + halves_text +
                                                         ") - a pseudo-symmetry, the refusal stands";
                        }
                        experiment_.SetSpaceGroup(sg);
                        result.error_model_isa = em_isa;
                        result.error_model_isa_asymptotic = em_isa_asymptotic;
                        result.error_model_isa_resolved = em_isa_resolved;
                        result.error_model_a = em_a;
                        result.error_model_b = em_b;
                        result.resolution_fit_A = res_fit;
                        result.resolution_fit_plain_A = res_fit_plain;
                        result.resolution_cut_plain_A = res_cut_plain;
                    }
                }
            }
            // After the arbitration, so a promoted run is not told that the metric hosts more
            // symmetry than a group it no longer has.
            WarnIfMetricHostsMoreSymmetry(result.consensus_cell,
                                          result.space_group.value_or(gemmi::get_spacegroup_p1()));
        }
        // A screw no axial reflection here could have shown (SearchSpaceGroupResult::unreached_screws), where the
        // group that search chose is the one adopted: the screw is open, as on a row never recorded. Report only -
        // nothing above read it.
        if (!sg_search.unreached_screws.empty() && result.space_group && !sg_search.candidates.empty()
            && sg_search.candidates.front().space_group.xhm() == result.space_group->xhm()) {
            std::string axes, alts;
            for (const auto &u : sg_search.unreached_screws) {
                axes += (axes.empty() ? "" : ", ") + std::string(1, u.axis);
                sg_search.undetermined_screws.push_back(u);
            }
            for (const auto &g : sg_search.unreached_screw_groups) {
                alts += " or " + g.xhm();
                sg_search.alternatives.push_back(g);
            }
            logger.Warning("The screw along {} is UNDETERMINED: its axial row could not show one - were the reflections a "
                           "screw would extinguish extinct, their measurement noise (against a pseudo-translation's "
                           "modulation where one holds the row) would still read short of the evidence a screw needs - "
                           "and none contradicts it. These data say {}{}; {} is written because a reflection file must "
                           "carry one group.",
                           axes, result.space_group->xhm(), alts, result.space_group->xhm());
        }
        result.space_group_search = sg_search;

        // A model whose cell is this lattice's scaled uniformly (ModelCellUniformScale): a wavelength suspicion,
        // reported only.
        if (model_group && model_cell.is_crystal() && result.consensus_cell && result.space_group && !geometry_prepass)
            if (const auto u = ModelCellUniformScale(model_cell, *model_group, gemmi::UnitCell(*result.consensus_cell),
                                                     *result.space_group)) {
                const std::string msg = fmt::format(
                        "The model's cell is this lattice's scaled uniformly by {:.4f} (every length within {:.4f} of "
                        "it, the angles within {:.1f} deg) - a WAVELENGTH suspicion rather than another cell: a "
                        "wrong header wavelength scales the cell exactly this way, and nothing on the diffraction "
                        "can see it. Were the model's cell right, the wavelength would be {:.5f} A, not {:.5f} A.",
                        u->scale, u->length_spread, u->angle_spread, experiment_.GetWavelength_A() * u->scale,
                        experiment_.GetWavelength_A());
                logger.Warning("{}", msg);
                result.warnings.push_back({PathologyCode::HEADER_WAVELENGTH, msg});
            }

        // Was a twin law possibly absorbed? Where a twin gate refused the adopted group and was
        // overruled, or where a group above P1 was adopted on data that read twin-like before the
        // search (the pre-promotion L-test), the merge in the subgroup is written beside the answer
        // too, with the law - so a refinement program can take the twin hypothesis without a re-run.
        // The answer itself is not touched by any of this.
        const bool pre_twin_like = result.pre_promotion_twinning && result.pre_promotion_twinning->twinning_suspected;
        // A model can test the twin hypothesis itself (the twin validation, molecular replacement's twin
        // comparison), so with one the merge in the subgroup is made wherever a metric re-ask promoted from the
        // indexed lattice's group, or the model is in a group with fewer rotations than the adopted one.
        // The perfect-twin hypotheses a refused promotion leaves beside the adopted group (SiblingTwinChoices),
        // reported on every run; and the one among them a model's own group is in - the model tests it as it
        // tests a subgroup's.
        if (!geometry_prepass && result.space_group && result.consensus_cell)
            sibling_choices = SiblingTwinChoices(*result.space_group, sg_search);
        std::optional<TwinSubgroupChoice> model_sibling;
        if (!sibling_choices.empty() && config_.model && !model_predicted && model_group) {
            const auto siblings = SiblingTwinChoices(
                    *result.space_group, sg_search,
                    ModelRotationsOnDataAxes(*model_group, model_cell, gemmi::UnitCell(*result.consensus_cell)));
            if (!siblings.empty())
                model_sibling = siblings.front();
        }
        const bool model_tests_twin =
                config_.model
                && (twin_metric_subgroup.has_value() || model_sibling.has_value()
                    || (!model_predicted && model_rotations > 0
                        && model_rotations < result.space_group->operations().sym_ops.size()));
        if (!geometry_prepass && result.space_group && sg_search.point_group_order > 1
            && (twin_overruled_subgroup || pre_twin_like || model_tests_twin)) {
            twin_choice = ChooseTwinSubgroup(*result.space_group, sg_search,
                                             twin_overruled_subgroup ? twin_overruled_subgroup
                                                                     : twin_metric_subgroup);
            twin_choice_group_number = result.space_group->number;
            twin_for_mr_only = !twin_overruled_subgroup && !pre_twin_like;
            // The model's group, where it is an index-2 subgroup of the adopted one on the data's axes, is the
            // twin hypothesis it asks to be tested in: the merge in another subgroup averages reflections the
            // model's symmetry does not relate. Made in place of the subgroup above where that one was only for
            // the model; beside it where the data asked for theirs, which the model does not change.
            if (model_tests_twin && model_group) {
                model_twin_choice = ChooseTwinSubgroup(
                        *result.space_group, sg_search, std::nullopt,
                        ModelRotationsOnDataAxes(*model_group, model_cell, gemmi::UnitCell(*result.consensus_cell)));
                if (!model_twin_choice && model_sibling) {
                    model_twin_choice = model_sibling;
                    sibling_for_model = model_sibling->subgroup.xhm();
                }
                if (model_twin_choice && twin_choice
                    && SortedRotations(model_twin_choice->subgroup.operations())
                       == SortedRotations(twin_choice->subgroup.operations()))
                    model_twin_choice.reset();
                if (model_sibling && model_twin_choice && model_twin_choice->sibling)
                    logger.Info("Twin hypothesis: the model's group {} is not a subgroup of {} but another index-2 "
                                "subgroup of the refused {}: perfectly twinned by {}, it merges as {} does - the "
                                "merge in {} is made for the model to test", model_group->xhm(),
                                result.space_group->xhm(), sg_search.refused_point_group_hm,
                                model_sibling->law.as_hkl().triplet(), result.space_group->xhm(),
                                model_sibling->subgroup.xhm());
                else if (model_twin_choice)
                    logger.Info("Twin hypothesis: the model's group {} asks for the merge in {}, with twin law {}, "
                                "made for the model to test", model_group->xhm(), model_twin_choice->subgroup.xhm(),
                                model_twin_choice->law.as_hkl().triplet());
                if (model_twin_choice && twin_for_mr_only) {
                    twin_choice = std::move(model_twin_choice);
                    model_twin_choice.reset();
                }
            }
            twin_choice_reason = twin_overruled_subgroup
                    ? fmt::format("a twin gate refused it ({}) and was overruled", twin_overruled_reason)
                    : pre_twin_like
                    ? fmt::format("the merge read twin-like before the space-group search ({})",
                                  TwinningVerdictLine(*result.pre_promotion_twinning))
                    : std::string("the model can test it");
            if (twin_choice)
                logger.Info("Twin hypothesis: {} was adopted, but {} - the merge in {} is written too, "
                            "with twin law {}", result.space_group->xhm(), twin_choice_reason,
                            twin_choice->subgroup.xhm(), twin_choice->law.as_hkl().triplet());
        }
    } else {
        // A space group was fixed by the user; surface it so the viewer/CLI can still show it.
        result.space_group = experiment_.GetGemmiSpaceGroup();
        // ...and record it, exactly as the search arm above does with the group it determined, or
        // the _process.h5 comes out with a cell but no group and re-merging it defaults to P1.
        if (const auto &sg = experiment_.GetGemmiSpaceGroup(); sg.has_value()) {
            end_msg.space_group_name = sg->xhm();
            end_msg.space_group_number = static_cast<uint64_t>(sg->number);
        }
    }

    search_mark.Stop();
    // The half cell's group, decided: what the pass in the doubled cell beside this one waits for.
    if (doubled_beside_ && !doubled_cell_pass_)
        doubled_beside_->SetHalfGroup(result.space_group);

    // The rocking width where the answer's merge was not made with it at the adopted group (merge_widths):
    // the user fixed the group, or a merge after that replaced it.
    if (rsm && is_rotation && !geometry_prepass && !config_.sweep_member && experiment_.GetGemmiSpaceGroup().has_value()
        && rsm->RockingWidths().size() > 1 && !widths_merged) {
        if (auto merge = merge_widths(sm.statistics.overall.d_min, false))
            sm = std::move(*merge);
    }

    // A sweep of several cannot decide its rocking width: alone, a wedge of a degree or two has no multiplicity
    // for the merges to agree or disagree on. It hands the joint merge, which has, its fulls under the best-fitting
    // width fitted beside the single one as well (ProcessResult::rocking_width_fulls), every decision of its
    // own still made with the single width.
    std::vector<ScaledFull> rocking_width_fulls;
    if (rsm && is_rotation && !geometry_prepass && config_.sweep_member && experiment_.GetGemmiSpaceGroup().has_value()
        && rsm->RockingWidths().size() > 1) {
        const gemmi::SpaceGroup group = *experiment_.GetGemmiSpaceGroup();
        const auto widths = rsm->RockingWidths();
        rsm->SetWriteBackPerFrameScale(false);
        rsm->SetExportScaledFulls(true);
        rsm->SetExportScaledFullsUncut(true);
        rsm->SetFrenchWilson(false);
        // Of the widths the fit tells from the single one, the one that fits the rocking curves best.
        int w = -1;
        for (int k = 1; k < static_cast<int>(widths.size()); ++k)
            if (!(widths[k].kappa == widths[0].kappa && widths[k].rlp_sigma_recipA == widths[0].rlp_sigma_recipA)
                && (w < 0 || widths[k].rss < widths[w].rss))
                w = k;
        if (w > 0) {
            rsm->UseRockingWidth(w);
            try {
                rocking_width_fulls = rsm->Run(/*for_search=*/false, /*full_stats=*/true,
                                               /*measure_cc_before_corrections=*/false, &group).scaled_fulls;
                result.rocking_width_kappa = widths[w].kappa;
                logger.Info("Rocking width ({:.3f} sigma_M)^2 + ({:.2e} 1/A x d)^2: its fulls handed to the joint "
                            "merge beside the single width's ({} fulls)", widths[w].kappa,
                            widths[w].rlp_sigma_recipA, rocking_width_fulls.size());
            } catch (const JFJochException &e) {
                if (IsResourceError(e))
                    logger.Warning("Rocking width ({:.3f} sigma_M)^2: not tested, its merge ran out of resources ({})",
                                   widths[w].kappa, e.what());
                else
                    logger.Info("Rocking width ({:.3f} sigma_M)^2: no merge ({})", widths[w].kappa, e.what());
            }
            rsm->UseRockingWidth(0);
        }
        rsm->SetWriteBackPerFrameScale(true);
    }

    TimingMark adoption_mark(logger, "adoption (setting, reference, guard)");

    // The files are written on other axes than the ones the space group was determined on in two
    // cases: to match something the user gave (a reference MTZ, a model, -C, -S), and to write the
    // standard setting. Both are relabellings made after every decision. The group's label goes
    // with the axes: the one experiment_ holds and the one the _process.h5 records (end_msg),
    // which differ where a model's enantiomorph was taken as a label only.
    const auto relabel_group = [&](const gemmi::Op &cob, const gemmi::SpaceGroup &moved) {
        const char old_centring = experiment_.GetSpaceGroupOrP1().centring_type();
        experiment_.SetSpaceGroup(moved);
        result.space_group = moved;
        if (end_msg.space_group_name.has_value())
            if (const gemmi::SpaceGroup *recorded = gemmi::find_spacegroup_by_name(*end_msg.space_group_name))
                if (const gemmi::SpaceGroup *m = SpaceGroupInBasis(*recorded, cob)) {
                    end_msg.space_group_name = m->xhm();
                    end_msg.space_group_number = static_cast<uint64_t>(m->number);
                }
        if (moved.centring_type() != old_centring) {
            result.consensus_centering = moved.centring_type();
            if (end_msg.rotation_lattice_type.has_value())
                end_msg.rotation_lattice_type->centering = moved.centring_type();
            result.rotation_lattice_type = end_msg.rotation_lattice_type;
        }
        // What the report names beside the group, on the same axes.
        if (result.space_group_search.has_value()) {
            auto &sgs = *result.space_group_search;
            if (sgs.sohncke_space_group.has_value())
                if (const gemmi::SpaceGroup *m = SpaceGroupInBasis(*sgs.sohncke_space_group, cob))
                    sgs.sohncke_space_group = *m;
            for (auto &alt : sgs.alternatives)
                if (const gemmi::SpaceGroup *m = SpaceGroupInBasis(alt, cob))
                    alt = *m;
            for (auto &u : sgs.undetermined_screws) {
                const auto row = HklOperator(cob).apply_to_hkl({{u.row[0], u.row[1], u.row[2]}});
                const int n_axes = (row[0] != 0) + (row[1] != 0) + (row[2] != 0);
                if (n_axes != 1)
                    continue;
                const int axis = row[0] != 0 ? 0 : row[1] != 0 ? 1 : 2;
                u.row = {std::abs(row[0]), std::abs(row[1]), std::abs(row[2])};
                u.axis = "abc"[axis];
                u.row_label = std::array<const char *, 3>{"h00", "0k0", "00l"}[axis];
            }
        }
    };
    // The indices the finalist ledger's P1 merge below (made from the scaler's own copy of the
    // observations) still has to be put through to reach the written frame, and the ones the
    // report states: every relabelling since the group was determined.
    gemmi::Op merge_to_written = gemmi::Op::identity();
    gemmi::Op determined_to_written = gemmi::Op::identity();
    // `relabelled`: the merged reflections are already in the new setting, free set included - made by the
    // validation started on the forecast from the same reflections the same way - so only the rest moves.
    const auto relabel_output = [&](const gemmi::Op &cob, const char *source,
                                    std::vector<MergedReflection> *relabelled = nullptr) {
        result.setting_source = source;
        if (cob == gemmi::Op::identity())
            return;
        const gemmi::SpaceGroup *moved = SpaceGroupInBasis(experiment_.GetSpaceGroupOrP1(), cob);
        if (moved == nullptr) {
            logger.Warning("No setting of {} is reached by the change of basis {}; the files keep "
                           "the axes the group was determined on",
                           experiment_.GetSpaceGroupOrP1().xhm(), IndexTriplet(HklOperator(cob)));
            return;
        }
        const gemmi::Op hkl = HklOperator(cob);
        if (relabelled == nullptr)
            sm.merged = ReindexMergedIntoAsu(sm.merged, hkl, experiment_.GetSpaceGroupOrP1(), *moved,
                                             experiment_.GetScalingSettings().GetMergeFriedel());
        else
            sm.merged = std::move(*relabelled);
        reseat_integrated(cob);
        relabel_group(cob, *moved);
        // The pseudo-translation was measured on the axes the group was determined on; its
        // vectors go onto the written ones with everything else.
        ChangeBasis(result.tncs, cob);
        // The free set is a function of the written index (RfreeFlags.h), so that every dataset of
        // a crystal form written on the same axes carries the same one: drawn again on these axes.
        if (relabelled == nullptr)
            AssignRfreeFlags(sm.merged, *moved, experiment_.GetScalingSettings().GetRfreeFraction(), 500,
                             result.consensus_cell, config_.nthreads);
        merge_to_written = merge_to_written.combine(hkl);
        determined_to_written = determined_to_written.combine(hkl);
        result.setting_operator = IndexTriplet(determined_to_written);
        const auto &uc = *result.consensus_cell;
        logger.Info("Written in {} (setting chosen by {}): reindexed by {} to a={:.3f} b={:.3f} c={:.3f} "
                    "alpha={:.2f} beta={:.2f} gamma={:.2f}", moved->xhm(), source,
                    IndexTriplet(hkl), uc.a, uc.b, uc.c, uc.alpha, uc.beta, uc.gamma);
    };

    // A reference MTZ (rotation): put the merge into the reference's frame before anything is
    // matched against it - its intensities and its free-R flags are keyed by its own indices. The
    // candidates are every description of the data's lattice on the reference's axes, and each of
    // the data's alternative indexings (twin laws) on top; the one whose intensities correlate
    // best with the reference is taken, the reflections are re-seated and re-merged in it, and the
    // group becomes the reference's own, in its own setting. Stills resolve the twin-law ambiguity
    // per image with ReindexAmbiguityResolver instead.
    if (rsm && !config_.reference_data.empty() && result.consensus_cell
        && experiment_.GetSpaceGroupNumber().has_value()) {
        const gemmi::SpaceGroup data_sg = experiment_.GetSpaceGroupOrP1();
        const gemmi::SpaceGroup ref_sg = config_.reference_space_group.value_or(data_sg);
        const auto choice = ChooseReferenceSetting(sm.merged, *result.consensus_cell, data_sg,
                                                   config_.reference_data, config_.reference_cell, ref_sg);
        const gemmi::Op hkl = HklOperator(choice.cob);
        result.reference_operator = IndexTriplet(hkl);
        result.setting_source = "REFERENCE";
        logger.Info("Reference: {} candidate frame(s) scored; CC with the reference {:.3f} as indexed, "
                    "{:.3f} under {}", choice.n_candidates, choice.identity_cc, choice.cc,
                    result.reference_operator);
        // The reference's group where the run merged in the same group type, in the reference's
        // setting; otherwise (-S overrode it) the run's own group on the reference's axes.
        const gemmi::SpaceGroup *moved = data_sg.number == ref_sg.number ? &ref_sg
                                                                       : SpaceGroupInBasis(data_sg, choice.cob);
        if (moved != nullptr && !(choice.cob == gemmi::Op::identity() && moved->xhm() == data_sg.xhm())) {
            if (!(choice.cob == gemmi::Op::identity()))
                reseat_integrated(choice.cob);
            relabel_group(choice.cob, *moved);
            // The engine is about to be remade in the reference's frame, and the twin-law merge is
            // made from it: its subgroup moves with the data.
            if (twin_choice && !MoveTwinSubgroupChoice(*twin_choice, choice.cob))
                twin_choice.reset();
            if (model_twin_choice && !MoveTwinSubgroupChoice(*model_twin_choice, choice.cob))
                model_twin_choice.reset();
            determined_to_written = determined_to_written.combine(hkl);
            result.setting_operator = IndexTriplet(determined_to_written);
            remake_engine();
            phase("Re-merging in the reference's frame");
            sm = scale_and_merge(moved->short_name(), false);
            const auto &uc = *result.consensus_cell;
            logger.Info("Reference: re-merged in its frame, {}: a={:.3f} b={:.3f} c={:.3f} alpha={:.2f} "
                        "beta={:.2f} gamma={:.2f}", moved->xhm(), uc.a, uc.b, uc.c, uc.alpha, uc.beta,
                        uc.gamma);
        }
    } else if (!geometry_prepass && config_.reference_data.empty() && result.consensus_cell
               && experiment_.GetGemmiSpaceGroup().has_value()) {
        // No reference: the standard setting, or the one the user asked for with -S / -C. A model
        // that fits can still move it below.
        const gemmi::SpaceGroup sg = *experiment_.GetGemmiSpaceGroup();
        const gemmi::SpaceGroup *target =
                user_fixed_sg_ && user_fixed_sg_->number == sg.number ? &*user_fixed_sg_ : nullptr;
        const std::optional<UnitCell> &target_cell = user_cell_;
        relabel_output(ChooseOutputSetting(*result.consensus_cell, sg, target, target_cell),
                       target_cell ? "CELL"
                       : target != nullptr && !target->is_reference_setting() ? "SPACE_GROUP" : "STANDARD");
    }

    // The group and the axes are final here, and everything written from now on reads this cell. A
    // group adopted after integration (a de-novo search on a lattice indexed in a lower class, -S, a
    // reference) can leave the free fit's metric under it - a C 1 2/c 1 with alpha 90.03 - and below
    // MAX_CONSTRAINED_METRIC_NOISE nothing above has touched it. The reflections stay as integrated.
    if (result.consensus_cell && experiment_.GetGemmiSpaceGroup().has_value()) {
        const gemmi::SpaceGroup &sg = *experiment_.GetGemmiSpaceGroup();
        if (const auto constrained = CellConstrainedToGroup(*result.consensus_cell, sg)) {
            const UnitCell &uc = *result.consensus_cell;
            logger.Info("Cell constrained to {}: a={:.4f} b={:.4f} c={:.4f} alpha={:.3f} beta={:.3f} "
                        "gamma={:.3f}, from the freely refined a={:.4f} b={:.4f} c={:.4f} alpha={:.3f} "
                        "beta={:.3f} gamma={:.3f}", sg.xhm(), constrained->a, constrained->b,
                        constrained->c, constrained->alpha, constrained->beta, constrained->gamma,
                        uc.a, uc.b, uc.c, uc.alpha, uc.beta, uc.gamma);
            result.consensus_cell = constrained;
            end_msg.unit_cell = result.consensus_cell;
        }
        if (end_msg.rotation_lattice.has_value()
            && CellConstrainedToGroup(end_msg.rotation_lattice->GetUnitCell(), sg).has_value())
            end_msg.rotation_lattice = SymmetrizeMetric(*end_msg.rotation_lattice, sg);
    }

    // The cell given with -C is refined as a prior, never dropped - and where the data refined away from it,
    // the user is told so.
    if (user_cell_ && result.consensus_cell && !geometry_prepass)
        if (const std::string msg = CellGivenDisagreement(*result.consensus_cell, *user_cell_); !msg.empty()) {
            logger.Warning("{}", msg);
            result.warnings.push_back({PathologyCode::CELL_NOT_AS_GIVEN, msg});
        }

    // A pass RunAllPasses is about to throw away and run again. Its report is never printed and
    // its files are overwritten seconds later, so everything below that only fills those in would
    // be spent on an answer nobody reads. Every trigger of a re-run is settled by here - the
    // integrator's background-starvation count (measured at integration), the fixed-group lattice
    // conflict (at indexing) and the search merge the quality guard reads (at the first merge) - so
    // a pass can tell that it is being superseded, which RunAllPasses cannot until it returns.
    // Only the refined passes ask: quality_guard_pass1_ holds the header-geometry pass they are
    // judged against and is set only while they run. The supercell guard is deliberately not asked
    // here - it compares this pass's cell against pass 1's rather than reading this pass's own
    // numbers - so a pass it re-runs still writes a report first.
    //
    // Nothing below this point is read by a later pass: the analyses are report-only (see each),
    // the files are rewritten by the pass that supersedes this one, and the one place that touches
    // experiment_ - the model frame - is undone by the SetSpaceGroup at the top of RunPipeline.
    //
    // So is a canonical pass the geometry walk is going to replace, where that answer is in by now
    // (GeometryWalkTakesRound). A refined pass run beside the rotation-scale walk is superseded too
    // where the walk overturns it (see RunAllPasses); it waits here for the walk's answer.
    // The pass in the doubled cell is a hypothesis, never re-run.
    superseded = !doubled_cell_pass_
            && ((!cancelled_ && quality_guard_pass1_ && quality_guard_pass1_->has_merge_statistics
                 && ((bragg_adaptive_ && bkg_starved_fraction_
                      && *bkg_starved_fraction_ > spot_width::BKG_STARVED_MAX_FRACTION)
                     || !RefinedPassIsWorse(*quality_guard_pass1_, result).empty()))
                || (lattice_arm_check_ && lattice_arm_check_->lost)   // only with a _process.h5 open, see above
                || GeometryWalkTakesRound(result, p.postrefine_ahead)
                || (rotation_scale_check_ && rotation_scale_check_->Overturns()));
    if (superseded) {
        logger.Info("This pass is going to be re-run, so it makes no report and writes no files.");
        Note("this pass is to be re-run (see the log); it writes nothing");
    } else if (!geometry_prepass) {
        Note(fmt::format("resolution {:.2f} A{}", sm.statistics.overall.d_min,
                         result.resolution_fit_A
                         ? fmt::format(" (CC1/2 fall-off at {:.2f} A)", *result.resolution_fit_A)
                         : std::string()));
        if (steps_)
            steps_->OnMerge(result, sm.statistics);
    }
    adoption_mark.Stop();

    const auto error_model_report = [&] {
        return ErrorModelReport{
                result.error_model_isa > 0 && result.error_model_isa_resolved
                        ? fmt::format("{:.2f}", result.error_model_isa) : "?",
                result.error_model_isa_asymptotic > 0 && result.error_model_isa_resolved
                        ? fmt::format("{:.2f}", result.error_model_isa_asymptotic) : std::string(),
                result.error_model_a > 0 ? fmt::format("{:.3f}", result.error_model_a) : std::string(),
                result.error_model_b > 0 ? fmt::format("{:.4e}", result.error_model_b) : std::string(),
                result.error_model_c > 0 ? fmt::format("{:.4e}", result.error_model_c) : std::string()};
    };
    // The two passes of the doubled-cell hypothesis meet here, each with its merge made (DoubledCellBeside):
    // the half cell's pass decides with both in hand, the answer goes on to its analyses, model and files,
    // and the other writes the reflection files of its merge - nothing else of what follows is read for it.
    const auto reflection_files_only = [&] {
        if (unmerged_mtz.valid())
            unmerged_mtz.wait();
        result.outputs->merged = MergedOutput{"", MergedMtzTable(sm.merged, *result.consensus_cell, experiment_,
                                                                 config_.provenance),
                                              sm.merged, *result.consensus_cell, experiment_, sm.statistics,
                                              error_model_report(), result.twinning, std::move(sm.scaled_fulls)};
        result.outputs->merged->cell_esd = result.cell_esd;
        if (keep_merged_reflections_)
            result.merged_reflections = sm.merged;
        result.has_merge_statistics = true;
        result.merge_statistics = sm.statistics;
    };
    if (doubled_cell_pass_ && doubled_beside_) {
        // The pass in the doubled cell hands its merge over - the merge its files are written from, as the
        // decision read it before - and waits for the half cell's pass to decide.
        result.merged_reflections = sm.merged;
        result.has_merge_statistics = true;
        result.merge_statistics = sm.statistics;
        doubled_beside_->SetMerged(&result);
        TimingMark mark(logger, "doubled cell's decision wait");
        const auto outcome = doubled_beside_->WaitDecision();
        mark.Stop();
        if (outcome == DoubledCellBeside::Abandoned) {
            result.outputs.reset();
            return false;
        }
        if (outcome == DoubledCellBeside::HalfCellStands) {
            reflection_files_only();
            return false;
        }
    } else if (doubled_beside_ && doubled_beside_->run && !geometry_prepass) {
        DoubledCellBeside &b = *doubled_beside_;
        if (superseded) {
            b.run->cancelled_ = true;
            b.Abandon();
        } else if (DoubledCellHeldByCentring(b.probe, result)) {
            b.Abandon();
        } else {
            Step("Doubled-cell hypothesis");
            TimingMark mark(logger, "doubled cell's merge wait");
            ProcessResult *const d = b.WaitMerged();
            mark.Stop();
            if (!d) {
                if (b.out_of_resources) {
                    logger.Warning("Doubled-cell hypothesis: the pass in the doubled cell ran out of memory beside this "
                                   "one - it is made again once this one is done");
                    Note("the doubled cell ran out of memory beside this pass: it is made again after it");
                } else {
                    logger.Warning("Doubled-cell hypothesis: the doubled cell merged nothing - the probed cell stays the answer");
                    Note("the doubled cell merged nothing");
                }
                b.Decide(DoubledCellBeside::Abandoned);
            } else {
                Note(fmt::format("merged beside this pass in {}: {} unique",
                                 d->space_group ? d->space_group->short_name() : std::string("P1"),
                                 d->merged_reflections.size()));
                b.verdict = DecideDoubledCell(b.probe, result, *d);
                if (b.verdict->adopted) {
                    Note("the doubled cell is adopted; this cell is written beside it");
                    // The steps from here on are the answer's.
                    if (steps_)
                        steps_->OnMerge(*d, d->merge_statistics);
                    b.run->steps_ = steps_;
                    steps_ = nullptr;
                    b.Decide(DoubledCellBeside::DoubledCellAdopted);
                    reflection_files_only();
                    return false;
                }
                Note("the probed cell stands; the doubled cell is written beside it");
                b.Decide(DoubledCellBeside::HalfCellStands);
            }
        }
    }
    if (!superseded && !geometry_prepass)
        Step("Analyses");
    TimingMark analyses_mark(logger, "analyses");
    // The cell's e.s.d.s (CellEsd.h), from the integrated observations as they stand here, made beside the
    // analyses, the model and the refinement, which read neither; taken with the unmerged MTZ (below). Rotation
    // only - a stills run keeps no per-image reflections to the end, and its crystals' cells differ by more than
    // any one is measured to.
    const auto start_cell_esd = [&] {
        return std::async(std::launch::async, [obs = GatherCellObservations(indexer->GetIntegrationOutcome(),
                                                                            config_.nthreads),
                                               sg = experiment_.GetSpaceGroupOrP1(),
                                               wavelength = experiment_.GetWavelength_A(), &logger = logger] {
            TimingMark mark(logger, "cell e.s.d.");
            return EstimateCellEsd(obs, sg, wavelength);
        });
    };
    std::future<std::optional<CellEsd>> cell_esd;
    const gemmi::Op cell_esd_frame = merge_to_written;
    const std::vector<Eigen::Matrix3d> cell_esd_basis = MetricBasis(experiment_.GetSpaceGroupOrP1());
    if (is_rotation && !geometry_prepass && !superseded && result.consensus_cell)
        cell_esd = start_cell_esd();
    // The answer's merge is made and in `sm`; a merge below (twin law, ledger) refills the arrays.
    if (rsm)
        rsm->ReleaseMergeScratch();

    // --finalist-ledger (see where it is read, below) is folded from a merge of its own: the same
    // observations in P1. It needs every node of the lattice integrated, which a fixed centred group
    // does not do.
    const bool p1_integration_complete =
            search_space_group || (indexer && indexer->GetPredictionCentring() == 'P');
    const bool finalist_ledger = config_.finalist_ledger && rsm && result.consensus_cell && write_output
                                 && config_.write_merged && !geometry_prepass && !superseded
                                 && p1_integration_complete && is_rotation;
    // The ledger's P1 merge is made from here on, beside the analyses. Nothing here reads what it
    // writes or writes what it reads: the engine merges its own copy of the observations, in a group
    // of its own rather than the experiment's, and writes no per-frame scale back onto the outcomes;
    // and nothing up to take_ledger_p1 calls the engine, changes the outcomes it was ingested from,
    // or changes the experiment. Its log lines are held and printed where it is taken.
    // The twin-law merge (see twin_choice), from the same engine as the answer's, to the resolution the
    // answer was cut at. Like the ledger's below, it merges the engine's own copy of the observations in
    // a group of its own and writes no per-frame scale back, so nothing the answer is made of sees it.
    const auto twin_law_merge = [&](const TwinSubgroupChoice &c) -> std::optional<RotationScaleMerge::Result> {
        if (!rsm || !result.consensus_cell || !write_output || !config_.write_merged || geometry_prepass || superseded)
            return std::nullopt;
        TimingMark mark(logger, "twin-law merge");
        phase("Merging in " + c.subgroup.short_name() + " (twin hypothesis)");
        rsm->SetWriteBackPerFrameScale(false);
        rsm->SetExportScaledFulls(false);
        rsm->SetFrenchWilson(false);
        const auto manual_d_min = experiment_.GetScalingSettings().GetHighResolutionLimit_A();
        rsm->SetDMinLimit(sm.statistics.overall.d_min);
        auto merge = rsm->Run(/*for_search=*/false, /*full_stats=*/true,
                              /*measure_cc_before_corrections=*/false, &c.subgroup);
        rsm->SetDMinLimit(manual_d_min);
        rsm->SetWriteBackPerFrameScale(true);
        return merge;
    };
    std::optional<RotationScaleMerge::Result> ledger_p1;
    Logger ledger_log = Logger::Buffered();
    std::future<RotationScaleMerge::Result> ledger_ahead;
    auto take_ledger_p1 = [&] {
        if (!ledger_ahead.valid()) return;
        TimingMark wait_mark(logger, "finalist ledger merge wait");
        ledger_p1 = ledger_ahead.get();
        wait_mark.Stop();
        rsm->SetLogger(logger);
        rsm->SetWriteBackPerFrameScale(true);
        ledger_log.ReplayInto(logger);
    };
    // The model step, from here to the files (ModelStage.h)
    ModelStage stage(ModelStageContext{
            .config = config_, .experiment = experiment_, .result = result, .merged = sm.merged,
            .statistics = sm.statistics,
            .hypotheses = {twin_choice, twin_choice_reason, twin_choice_group_number, twin_for_mr_only,
                           model_twin_choice, sibling_choices, sibling_for_model},
            .model_predicted = model_predicted, .model_group = model_group, .user_fixed_sg = user_fixed_sg_,
            .ambiguity_warning_text = ambiguity_warning_text,
            .merge_to_written = merge_to_written, .determined_to_written = determined_to_written,
            .merge_in = twin_law_merge,
            .reseat_integrated = reseat_integrated,
            .relabel_output = [&](const gemmi::Op &cob, const char *source, std::vector<MergedReflection> *relabelled) {
                relabel_output(cob, source, relabelled);
            },
            .phase = phase,
            .step = [this](const std::string &title) { Step(title); },
            .note = [this](const std::string &text) { Note(text); },
            .cut = [this] { return config_.fast_live && cancelled_; },
            .cancel = cancelled_.RunFlag(),
            .release_merge_engine = [&] {
                if (!ledger_ahead.valid())
                    rsm.reset();
                return rsm && rsm->OnGPU() ? rsm->DeviceBytes() : size_t{0};
            },
            .merge_engine_bytes = [&] { return rsm && rsm->OnGPU() ? rsm->DeviceBytes() : size_t{0}; },
            .take_ledger = take_ledger_p1,
            // The search started on the geometry pre-pass's merge, where there is one, taken over where it holds
            // on this one - not where the twin hypothesis' merge is searched too, as that search is this merge's
            // own.
            .carry_mr = [this](const std::vector<MRMerge> &merges, Logger &log,
                               size_t merge_on_card) -> std::optional<MolecularReplacementResult> {
                if (!early_mr_ || merges.size() != 1)
                    return std::nullopt;
                TimingMark early_mark(log, "early molecular replacement wait");
                try {
                    MolecularReplacementResult early = early_mr_->run.get();
                    early_mark.Stop();
                    early_mr_->log.ReplayInto(log);
                    return CarryMolecularReplacement(
                            early, {"geometry pre-pass's merge", &early_mr_->merged, early_mr_->cell,
                                    early_mr_->space_group},
                            merges[0], log, static_cast<size_t>(config_.nthreads), merge_on_card);
                } catch (const std::exception &e) {
                    log.Warning("Molecular replacement on the geometry pre-pass's merge failed ({}) - searched again",
                                e.what());
                }
                return std::nullopt;
            },
            .forecast_card = Card(1)}, logger);
    stage.MakeHypothesisMerges(write_output && !geometry_prepass && !superseded);
    // --finalist-ledger: the P1 merge it is folded from, made from here on beside the analyses (see above).
    if (finalist_ledger) {
        rsm->SetWriteBackPerFrameScale(false);
        rsm->SetExportScaledFulls(false);
        rsm->SetFrenchWilson(false);
        rsm->SetLogger(ledger_log);
        ledger_ahead = std::async(std::launch::async, [&rsm] {
            return rsm->Run(/*for_search=*/false, /*full_stats=*/true,
                            /*measure_cc_before_corrections=*/false, &gemmi::get_spacegroup_p1());
        });
    }

    const auto &twin_sg_opt = experiment_.GetGemmiSpaceGroup();
    const gemmi::SpaceGroup *twin_sg = twin_sg_opt ? &*twin_sg_opt : nullptr;

    // Diffraction anisotropy (see where it is reported, below), made beside the analyses that come
    // before it: it reads the merge, the integrated observations and the per-frame scales the merge
    // wrote back, none of which they change, and most of it is gathering the observations. It runs on
    // beside the molecular replacement too (finish_analyses), so it takes its own copy of the group: the
    // enantiomorph relabelling there changes the experiment's.
    std::future<decltype(sm.statistics.anisotropy)> anisotropy;
    if (!geometry_prepass && !superseded && result.consensus_cell) {
        AnisotropyRunInfo aniso_run;
        if (sm.statistics.sweep_quality.measured && sm.statistics.sweep_quality.sweep_deg > 0.0f)
            aniso_run.observed_rotation_deg = sm.statistics.sweep_quality.sweep_deg;
        aniso_run.dose_term_in_scale_model = experiment_.GetScalingSettings().GetCorrectionSurfaces();
        aniso_run.radiation_damage_relative_b = sm.statistics.radiation_damage_delta_b;
        aniso_run.nthreads = config_.nthreads;
        const float wedge_deg = experiment_.GetGoniometer() ? experiment_.GetGoniometer()->GetWedge_deg() : 0.0f;
        anisotropy = std::async(std::launch::async,
                [&, aniso_run, wedge_deg, cell = *result.consensus_cell, sg = twin_sg_opt,
                 rotation = experiment_.IsRotationIndexing()] {
            const gemmi::SpaceGroup *g = sg ? &*sg : nullptr;
            return AnalyzeAnisotropy(sm.merged,
                                     ScaledObservations(indexer->GetIntegrationOutcome(), rotation, g,
                                                        wedge_deg, 0.5, config_.nthreads, STILLS_FLOOR_OBSERVATIONS),
                                     cell, g, aniso_run);
        });
    }
    // fast_live, cut (the broker's deadline or a cancel): the model is left out, and the files are written
    // as a run without one writes them. Asked again before the search below.
    const auto model_cut = [&] { return stage.ModelCut(); };
    // With a model to validate, the walk's answer is waited for: the model stage is the largest part of such a
    // run, and spent on a merge the walk replaces it is spent twice (GeometryWalkProbePending). Where the answer
    // waits on the probe, what the model stage would let go of the card first goes now - the indexers, and the
    // merge engine where the ledger's merge does not keep it - so that the probe can run.
    if (result.consensus_cell && write_output && config_.model && !geometry_prepass && !superseded
        && GeometryWalkProbePending(result, p.postrefine_ahead)) {
        if (census_future.valid())
            census_future.wait();
        p.indexer_pool.reset();
        if (!ledger_ahead.valid())
            rsm.reset();
        AwaitGeometryWalkProbe(p.gpu_merge, rsm && rsm->OnGPU() ? rsm->DeviceBytes() : 0);
        if (GeometryWalkTakesRound(result, p.postrefine_ahead)) {
            superseded = true;
            logger.Info("This pass is going to be re-run, so it validates no model, makes no report and writes "
                        "no files.");
            Note("this pass is to be re-run (see the log); it writes nothing");
        }
    }
    const bool model_run = result.consensus_cell && write_output && config_.model && !geometry_prepass
                           && !superseded && !model_cut();
    // Nothing indexes after the merge, so the image pass's indexers - an FFT indexer keeps its transform
    // buffers and histograms on the card, 0.8 GB for the two of a rotation run - go before the model is
    // validated or searched for, once the leftover-lattice census, the last to use them, has ended.
    if (model_run) {
        if (census_future.valid()) {
            TimingMark census_mark(logger, "leftover-lattice census wait (model)");
            census_future.wait();
        }
        p.indexer_pool.reset();
        // The model's GPU budget is 80% of the card less what the merge still holds, so from here the merge
        // holds the card: a speculative probe not started yet waits for it to end (GPUMerge), and one let
        // beside it is waited for. That is a probe pass of seconds: this long means it is stuck, and the
        // model goes on as it would have without it.
        if (p.gpu_merge)
            p.gpu_merge->Holds(get_gpu_total_memory(Card(0)));
        TimingMark beside_mark(logger, "GPU work beside wait (model)");
        wait_for_gpu_work_beside(std::chrono::minutes(10));
    }
    // The merge is done with its engine - nothing below reads it but the finalist ledger's P1 merge,
    // which runs on it beside the validation - so the device memory it holds goes back before the
    // validation decides, from the card's total, what goes on its GPU. Where the ledger's merge keeps
    // it, what it holds is counted against the card by every validation here, the same for each, so
    // that one started on the forecast decides as the one it stands in for would.
    if (model_run && !ledger_ahead.valid())
        rsm.reset();
    // What the run holds beside the model's steps from here on: its reflections, and the merge engine where the
    // ledger's merge still runs on it.
    if (model_run)
        host_held.Set(reflection_bytes + (rsm ? rsm->HostIngestBytes() + rsm->HostMergeBytes() : 0));
    // The model's validation, or its molecular replacement, started beside the analyses below
    stage.StartBeside(model_run, rsm && rsm->OnGPU() ? rsm->DeviceBytes() : 0);
    // Not on the geometry pre-pass, nor on a superseded one: the analysis goes into that pass's
    // statistics text and its written reflections, and neither survives the run. The promotion flag
    // below is a different thing - it is what the SEARCH did, the second pass reads it, and it is
    // set either way.
    if (!geometry_prepass && !superseded) {
        // Translational pseudo-symmetry first: its verdict is an input to the twinning analysis,
        // which must not read its own L-test when a non-half-integer pseudo-translation has biased
        // it. Reporting only - no reflection and no merge depends on the outcome, so a sweep of a joint
        // run, which reports nothing of its own, does not measure it.
        TimingMark tncs_mark(logger, "analyses/tNCS");
        if (result.consensus_cell && !config_.sweep_member)
            result.tncs = AnalyzeTranslationalNCS(sm.merged, gemmi::UnitCell(*result.consensus_cell),
                                                  twin_sg, 30, 0, config_.nthreads);
        tncs_mark.Stop();
        if (result.tncs.detected)
            logger.Warning("Translational pseudo-symmetry: Patterson off-origin peak {:.1f}% of the "
                           "origin at ({:.3f}, {:.3f}, {:.3f}), {:.1f} A - declare it to the "
                           "molecular-replacement program",
                           result.tncs.peak_percent, result.tncs.vector_frac[0],
                           result.tncs.vector_frac[1], result.tncs.vector_frac[2],
                           result.tncs.vector_length_A);
        // Without the reflections the lattice centring extinguishes, as the pre-promotion test
        // above is measured: the merged ASU of a centred group still holds keys in the absent
        // class (the merge writes what it was given), they are noise rather than intensities,
        // and an L-test partner step that lands on one pairs a real reflection with an absent.
        // This is the number the user reads, so it is the one that must be treated.
        const char twin_centring = twin_sg ? twin_sg->centring_type()
                                   : end_msg.rotation_lattice_type.has_value()
                                     ? end_msg.rotation_lattice_type->centering : 'P';
        const std::optional<gemmi::UnitCell> twin_cell =
                result.consensus_cell ? std::optional<gemmi::UnitCell>(*result.consensus_cell) : std::nullopt;
        TimingMark twinning_mark(logger, "analyses/twinning");
        result.twinning = AnalyzeTwinning(sm.merged, twin_sg, 20,
                                         TranslationalNCSVectorForLTest(result.tncs), twin_centring,
                                         twin_cell ? &*twin_cell : nullptr);
        twinning_mark.Stop();
        // Set on the struct the text below is rendered from. AnalyzeTwinning returns a fresh result
        // with this flag clear, so setting it only afterwards left the statistics text asserting
        // "No twinning: the Laue class is holohedral" as a fact while the report, rendering the same
        // struct once the flag was set, said the opposite - two twin verdicts from one run, with the
        // flat one landing on exactly the case the flag exists for. (Assigning it before the call
        // would not do: the call replaces the whole struct.)
        result.twinning.laue_class_was_chosen_by_promotion = promoted_point_group;
        // A refusal that stood on the twin-immune zone names the law: the first operator the
        // refused group adds, at the fraction its own disagreement implies (a lower bound). Both are
        // replaced below by the law whose own pairs agree best, once every law of the lattice has been
        // read: the fraction here is the mean H over ALL the operators the refused group added, or the
        // L-test's, and neither is the headlined law's own - a 3-fold crystal twinned at 0.4 by one of
        // its three laws was headlined at 0.20 beside its law's own H reading 0.40.
        if (twin_sg && result.space_group_search
            && result.space_group_search->refused_point_group_representative
            && result.twin_zone_refusal_stood) {
            const auto &sgs = *result.space_group_search;
            const gemmi::GroupOps hi = sgs.refused_point_group_representative->operations();
            const gemmi::GroupOps lo = twin_sg->operations();
            for (const auto &op : hi.derive_symmorphic().sym_ops) {
                if (op.det_rot() <= 0) continue;
                const bool in_lower = std::any_of(lo.sym_ops.begin(), lo.sym_ops.end(),
                                                  [&](const gemmi::Op &o) { return o.rot == op.rot; });
                if (in_lower) continue;
                result.twinning.twin_law_operator = gemmi::Op{op.rot, {0, 0, 0}, 'x'}.as_hkl().triplet();
                break;
            }
            // The fraction: the refused operators' own H where the H gate measured it, else the
            // L-test of the merge before the search (a twin fraction that does not depend on the
            // promotion), else the perfect twin every operator statistic reads as symmetry.
            result.twinning.twin_law_fraction =
                    std::isfinite(sgs.refused_twin_fraction) ? sgs.refused_twin_fraction
                    : result.pre_promotion_twinning
                              && result.pre_promotion_twinning->twin_fraction_source != TwinFractionSource::None
                      ? result.pre_promotion_twinning->estimated_twin_fraction : 0.5;
        }
        if (result.tncs.measurable)
            stats_text << TranslationalNCSToText(result.tncs) << "\n";
        stats_text << TwinningAnalysisToText(result.twinning) << "\n";
    }
    // Mark the conclusion as non-authoritative when the Laue class was reached by a promotion the
    // search itself made, so the text cannot claim "no twin law exists" on its own say-so.
    result.twinning.laue_class_was_chosen_by_promotion = promoted_point_group;

    // How the crystal sat on the spindle (MergeAnalyses.h)
    if (experiment_.IsRotationIndexing() && twin_sg && end_msg.rotation_lattice.has_value())
        if (const auto gonio = experiment_.GetGoniometer())
            if (const auto lost = SpindleAnalysis(*twin_sg, *end_msg.rotation_lattice, gonio->GetAxis(),
                                                  experiment_.GetWavelength_A(), sm.merged, result, stats_text, logger))
                end_msg.spindle_lost_unique_fraction = static_cast<float>(*lost);

    // The indexing-ambiguity advisory (MergeAnalyses.h)
    if (result.consensus_cell && twin_sg != nullptr)
        ambiguity_warning_text = IndexingAmbiguityAdvisory(sm.merged, *result.consensus_cell, *twin_sg,
                                                           ambiguity_reference, experiment_.IsRotationIndexing(),
                                                           config_.nthreads, result, stats_text, logger);

    // Dataset-wide Wilson B-factor estimate (like XDS's WILSON LINE B). Diagnostic only - it is not
    // fed back into scaling; it just lands in the printed statistics, the mmCIF, and the log, none
    // of which the geometry pre-pass or a superseded pass produces.
    if (!geometry_prepass && !superseded) {
        const GlobalWilsonB wilson = CalcGlobalWilsonB(sm.merged);
        sm.statistics.wilson_b = wilson.b;
        sm.statistics.wilson_b_correlation = wilson.correlation;
        sm.statistics.wilson_b_d_low_A = wilson.d_low_A;
        sm.statistics.wilson_b_d_high_A = wilson.d_high_A;
        if (std::isfinite(wilson.b) && wilson.b > 0.0)
            logger.Info("Wilson B-factor estimate: {:.2f} A^2 (correlation {:.3f}, {} shells, fitted over "
                        "{:.2f}-{:.2f} A)", wilson.b, wilson.correlation, wilson.n_shells, wilson.d_low_A,
                        wilson.d_high_A);

        // Diffraction anisotropy. It describes the data and corrects no intensity; its tensor is
        // used only as the Wilson prior of the amplitudes, below. The tensor and its resolution signature come from
        // the merged intensities; the error bar the verdict is gated on has to come from the
        // unmerged observations, because a merge has exact Laue symmetry by construction and the
        // tensor directions the symmetry forbids - the only place a dataset measures its own
        // systematic error - are identically zero in it.
        if (anisotropy.valid()) {
            // The amplitudes are the one place the tensor is used: French-Wilson with the Wilson
            // prior of each reflection taken along its own direction. The intensities and
            // everything measured on them above are left as they are. The tensor is the analysis'
            // own, fitted to the merge alone (AnisotropyPriorHKL), so the model work does not wait for
            // the rest of the analysis, which is taken once that is done (finish_analyses). The analysis
            // reads the intensities only; French-Wilson writes the amplitudes only.
            FrenchWilsonOptions fw_opts;
            fw_opts.num_threads = config_.nthreads;
            fw_opts.anisotropy_hkl = AnisotropyPriorHKL(sm.merged, gemmi::UnitCell(*result.consensus_cell),
                                                        twin_sg);
            ApplyFrenchWilson(sm.merged, experiment_.GetSpaceGroupOrP1(), fw_opts);
        } else if (rsm) {
            // No tensor: the isotropic prior. The rotation merge leaves its amplitudes to here.
            FrenchWilsonOptions fw_opts;
            fw_opts.num_threads = config_.nthreads;
            ApplyFrenchWilson(sm.merged, experiment_.GetSpaceGroupOrP1(), fw_opts);
        }
    }

    // The anisotropy and the statistics text it ends, once the model work has gone ahead: before the
    // validation below, which edits the text and moves the merge to the model's frame, or after the
    // molecular replacement.
    const auto finish_analyses = [&] {
        if (anisotropy.valid()) {
            TimingMark anisotropy_mark(logger, "analyses/anisotropy wait");
            sm.statistics.anisotropy = anisotropy.get();
            anisotropy_mark.Stop();
            stats_text << AnisotropyToText(sm.statistics.anisotropy) << "\n";
        }
        stats_text << sm.statistics;
        result.merge_statistics_text = stats_text.str();
        result.has_merge_statistics = true;
        result.merge_statistics = sm.statistics;
    };
    result.reference_merge_statistics = sm.reference_statistics;
    result.reference_isa = sm.reference_isa;

    // Per-image form of the sweep-quality ranges, for the _process.h5: one code per image, 0 where
    // the image is in no flagged range, plus the vocabulary the codes index. Only filled when the
    // diagnostic ran, so absent datasets mean "not looked for" rather than "all clean". The
    // disposition rides alongside as a second per-image array: what the reason SAW and what became
    // of the frame are different statements, and a consumer needs both.
    if (sm.statistics.sweep_quality.measured) {
        const auto &sq = sm.statistics.sweep_quality;
        end_msg.sweep_quality.assign(end_msg.max_image_number, 0);
        for (const auto &r : sq.ranges)
            for (int64_t i = std::max<int64_t>(0, r.first_image);
                 i <= r.last_image && i < static_cast<int64_t>(end_msg.sweep_quality.size()); ++i)
                end_msg.sweep_quality[i] = static_cast<uint8_t>(r.reason) + 1;
        for (int r = 0; r <= static_cast<int>(SweepQualityReason::InconsistentWithMerge); ++r)
            end_msg.sweep_quality_reasons.emplace_back(
                    SweepQualityReasonCode(static_cast<SweepQualityReason>(r)));
        end_msg.frame_disposition.assign(
                sq.frame_disposition.begin(),
                sq.frame_disposition.begin()
                        + std::min<int64_t>(end_msg.max_image_number, sq.frame_disposition.size()));
        for (int d = 0; d <= static_cast<int>(FrameDisposition::Rejected); ++d)
            end_msg.frame_disposition_codes.emplace_back(
                    FrameDispositionCode(static_cast<FrameDisposition>(d)));
    }
    result.merged_i_sigma = MergedISigmaSample(sm.merged);
    result.has_reference = !config_.reference_data.empty();

    MatchReferenceFreeFlags(sm.merged, config_.reference_data, config_.reference_has_free_flags,
                            experiment_.GetSpaceGroupOrP1(), result, logger);

    // The radiation-damage and sweep-quality reports: text, so a superseded pass makes neither
    if (experiment_.IsRotationIndexing() && !superseded)
        SweepReports(indexer->GetIntegrationOutcome(), sm.statistics, result, logger);

    analyses_mark.Stop();

    // The model placed: validated (rigid body) against the answer's merge and the twin hypothesis', or searched for by
    // molecular replacement; the answer relabelled into its frame. The analyses end before the validation, which
    // edits their text, or after the molecular replacement.
    stage.Place(finish_analyses);

    // The cell's e.s.d.s, started beside the analyses (above), are those of the integrated observations the
    // unmerged MTZ below is written from, with the indexing and the group final once the model has been read:
    // made again where the model has since put the observations on other axes or the group on another metric.
    if (cell_esd.valid() && !superseded
        && (!(merge_to_written == cell_esd_frame) || MetricBasis(experiment_.GetSpaceGroupOrP1()) != cell_esd_basis))
        cell_esd = start_cell_esd();

    // The unmerged MTZ (kept with the other outputs, see there) is built from here on, beside the
    // refinement and the reflection files: the indexing and the group it is written in are final once the
    // model has been read, and nothing after this changes the integrated observations it reads. It gets its
    // own copy of the experiment.
    // The fulls carry the index they were measured at in the scaler's frame; every relabelling the merged
    // reflections went through since (merge_to_written) takes them to the written one - the outcomes' indices,
    // which the unmerged MTZ matches them on, and those of the .hkl.
    if (!(merge_to_written == gemmi::Op::identity()))
        for (auto *fulls : {&sm.scaled_fulls, &rocking_width_fulls})
            for (auto &f : *fulls) {
                const gemmi::Op::Miller h = merge_to_written.apply_to_hkl({{f.h, f.k, f.l}});
                f.h = h[0]; f.k = h[1]; f.l = h[2];
            }
    result.rocking_width_fulls = std::move(rocking_width_fulls);
    if (full && write_output && !geometry_prepass && !superseded && result.consensus_cell
        && config_.export_unmerged && config_.unmerged_stream && is_rotation) {
        unmerged_mtz = std::async(std::launch::async,
                                  [&outcomes = indexer->GetIntegrationOutcome(),
                                   cell = *result.consensus_cell, x = experiment_,
                                   &provenance = config_.provenance, nthreads = config_.nthreads,
                                   out = config_.unmerged_stream("_unmerged.mtz"),
                                   // read until the reflection files below take them, which wait for it
                                   fulls = config_.write_merged ? &sm.scaled_fulls : nullptr] {
            return WriteUnmergedMtz(outcomes, cell, x, true, provenance, nthreads, fulls, *out);
        });
    }

    // The symmetry hypotheses a refused promotion leaves, on the axes the answer is written on: report only
    stage.ReportSymmetryHypotheses();

    // The placement's notes, the refinement (and the rival hypothesis') and the model's files
    stage.Refine();

    if (cell_esd.valid() && !superseded) {
        result.cell_esd = cell_esd.get();
        if (result.cell_esd)
            LogCellEsd(*result.cell_esd, logger);
    }

    // Not on the geometry pre-pass, and not on a pass that is going to be re-run. Pass 1 exists to
    // choose the space group and post-refine the geometry; the pass after it remakes these outputs
    // seconds later at the refined geometry, and that is the answer anyone reads. The quality guard is
    // unaffected: it reads the search merge, which is made well above this.
    if (result.consensus_cell && write_output && config_.write_merged && !geometry_prepass
        && !superseded) {
        phase("Reflection files");
        Step("Writing files");
        TimingMark writing_mark(logger, "reflection outputs");
        const ErrorModelReport em_report = error_model_report();
        MtzTable merged_mtz = MergedMtzTable(sm.merged, *result.consensus_cell, experiment_, config_.provenance);
        // The unmerged MTZ reads the fulls until it is made.
        if (unmerged_mtz.valid())
            unmerged_mtz.wait();
        result.outputs->merged = MergedOutput{"", std::move(merged_mtz),
                                              sm.merged, *result.consensus_cell, experiment_, sm.statistics,
                                              em_report, result.twinning, std::move(sm.scaled_fulls)};
        result.outputs->merged->cell_esd = result.cell_esd;
        if (keep_merged_reflections_)
            result.merged_reflections = sm.merged;
        // The twin hypothesis' and the model's choice's reflection files beside it
        stage.Files(em_report);
        if (!config_.group_names.empty()) {
            if (rsm)
                logger.Warning("The groups of the split description are merged for stills only; this rotation run "
                               "writes the merge of all its frames");
            else
                result.outputs->groups = MergeStillsGroups(
                        experiment_, indexer->GetIntegrationOutcome(),
                        GroupsOfProcessed(config_.image_group, p.start_image, config_.stride,
                                          indexer->GetIntegrationOutcome().size()),
                        config_.group_names,
                        stills_error_model_, sm.merged, *result.consensus_cell, twin_sg,
                        config_.reference_data, config_.provenance, em_report, result.twinning, config_.nthreads,
                        logger, stills_spill_);
            // Each group against the run's model, and every other group against the reference beside the null of
            // the reference's two halves
            stage.Groups([&] {
                const std::string &ref = config_.group_names[config_.reference_group];
                const std::vector<int32_t> processed = GroupsOfProcessed(
                        config_.image_group, p.start_image, config_.stride, indexer->GetIntegrationOutcome().size());
                return MergeStillsGroups(
                        experiment_, indexer->GetIntegrationOutcome(), HalvesOf(processed, config_.reference_group),
                        {ref + "_half1", ref + "_half2"},
                        stills_error_model_, sm.merged, *result.consensus_cell, twin_sg, config_.reference_data,
                        config_.provenance, em_report, result.twinning, config_.nthreads, logger, stills_spill_);
            });
        }
        writing_mark.Stop();

        // FINALIST LEDGER (--finalist-ledger), report-only and deliberately behind a flag: these
        // numbers are an instrument, and reading them as a decision before they are calibrated is
        // the one way this can do harm.
        //
        // It is folded from the P1 merge started above, because that is the substrate the whole
        // space-group audit says is missing and nothing else in the run has: the same observations
        // at full resolution, production-scaled with the correction surfaces fitted, and folded
        // under NO symmetry - so every hypothesis can be folded from it on equal terms. It also
        // carries half-set intensities, which is what lets the random-noise R floor be formed - the
        // only reference available to the first step out of P1, and the reason this cannot be done
        // from the stored MTZ afterwards. Say why there is none: a user who gave the flag and got
        // no table would otherwise have to read this function to find out whether the instrument
        // declined, or the crystal simply had nothing to report.
        if (config_.finalist_ledger && !finalist_ledger)
            logger.Warning("No finalist ledger: it is folded from a P1 merge, and this run makes none ({}).",
                           !is_rotation ? "stills - the ledger is rotation-only for now"
                           : "a fixed centred space group's absences were never predicted, so a P1 "
                             "merge would be missing whole centring classes");
        if (finalist_ledger) {
            TimingMark mark(logger, "finalist ledger");
            take_ledger_p1();
            // The scaler still holds the observations in the indexing they were merged in, so every
            // relabelling since (the written setting, the model's indexing) is applied to this merge
            // too, so it is read on the axes of the merged output and of the cell it is read with.
            std::vector<MergedReflection> p1 = std::move(ledger_p1->merged);
            if (!(merge_to_written == gemmi::Op::identity()))
                p1 = ReindexMergedIntoAsu(p1, merge_to_written, gemmi::get_spacegroup_p1(),
                                          experiment_.GetScalingSettings().GetMergeFriedel());

            // Twin-immune zone evidence for each 2-fold the adopted group holds, read on this merge
            // because it is folded under no symmetry, at full resolution and production-scaled.
            // Report-only: nothing reads it back.
            const auto determined = experiment_.GetGemmiSpaceGroup();
            if (determined.has_value() && determined->number > 1) {
                // The pseudo-translation the zone is normalised by is measured on THIS merge, not
                // taken from `result.tncs`. That one is fitted on the adopted group's merge, and
                // where the pseudo-translation is not compatible with the adopted symmetry that
                // merge has already averaged across its own phase classes, so the vector fitted
                // there is poorly determined - measured on one crystal, the correlation between E^2
                // and cos(2 pi h.u) reads 0.04 on the group merge against 0.25 here, with the
                // optimum elsewhere entirely, and a vector that names the wrong classes normalises
                // the zone by noise. It is also the basis this merge is indexed on: a change of
                // basis committed by the search leaves a vector measured before it pointing
                // somewhere else.
                const auto p1_tncs = AnalyzeTranslationalNCS(
                        p1, gemmi::UnitCell(*result.consensus_cell), nullptr, 30, 0, config_.nthreads);
                result.twin_immune_zones = AnalyzeTwinImmuneZones(
                        p1, gemmi::UnitCell(*result.consensus_cell), *determined,
                        TranslationalNCSVectorForLTest(p1_tncs), config_.nthreads,
                        result.space_group_search ? result.space_group_search->twin_fraction_outside : 0.0);
                if (!result.twin_immune_zones->zones.empty())
                    logger.Info("{}", TwinImmuneZonesToText(*result.twin_immune_zones));
            }

            SearchSpaceGroupOptions lopt;
            lopt.nthreads = static_cast<size_t>(std::max(1, config_.nthreads));
            lopt.merge_friedel = experiment_.GetScalingSettings().GetMergeFriedel();
            lopt.cell = gemmi::UnitCell(*result.consensus_cell);
            lopt.enumerate_all_settings = true;
            lopt.enumerate_all_rotation_sets = true;
            lopt.merge_isa = ledger_p1->isa;   // the error model this merge was scaled with
            const auto led = SearchSpaceGroup(p1, lopt);
            logger.Info("Finalist ledger on the full-resolution P1 merge ({} reflections):\n{}",
                        p1.size(), FinalistLedgerToText(led));
        }
    }
    return false;
}
