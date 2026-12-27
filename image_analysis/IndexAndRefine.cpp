// SPDX-FileCopyrightText: 2025 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <algorithm>
#include <cmath>
#include <limits>
#include <cstdlib>
#include <unordered_map>
#include "IndexAndRefine.h"
#include "../common/ThreadAffinity.h"
#include "../common/ParallelFor.h"
#include <Eigen/Dense>

#include "bragg_integration/CalcISigma.h"
#include "bragg_integration/SystematicAbsence.h"
#include "geom_refinement/XtalOptimizer.h"
#include "indexing/AnalyzeIndexing.h"
#include "indexing/FFTIndexer.h"
#include "indexing/MultiLatticeSearch.h"
#include "lattice_search/LatticeSearch.h"
#include "scale_merge/ReindexAmbiguity.h"
#include "scale_merge/ScaleOnTheFly.h"
#include "scale_merge/SublatticeRelabel.h"

namespace {
    // Iterations the offline geometry refinement is allowed, standing in for the 40 ms the online path
    // spends. Ceres' own default is 50; the per-image problem is small and converges well inside that,
    // so this bounds the pathological case rather than the normal one.
    constexpr int OFFLINE_REFINE_ITERATIONS = 50;

    // How far the predictor has to walk each index for THIS crystal. The predictor keeps only
    // reflections with |q| <= 1/d_min, and h = a.q for the real-space axis a, so |h| <= a/d_min exactly
    // (Cauchy-Schwarz, equality when a lies along q) - and independently |k| <= b/d_min, |l| <= c/d_min.
    // Each index is therefore bounded by its OWN axis, which is why the limits are per-axis: a single
    // cube would have to be sized for the longest axis and would walk the short ones far past anything
    // the resolution cut can keep. One index of margin covers the rounding.
    int MaxIndexForAxis(float axis_A, float d_min_A) {
        return static_cast<int>(std::ceil(axis_A / d_min_A)) + 1;
    }

    // The resolution the prediction walks out to: an explicit setting, else as far as the detector
    // reaches. The predictor drops any reflection that misses the detector anyway, so this bound cannot
    // add reflections the geometry does not offer - it only decides how much of the lattice is examined,
    // which is why the detector's own reach is the right default and a fixed number was not. A geometry
    // with no scattering angle at all (no distance, no wavelength) reports 0, which is not a resolution
    // to divide by; nothing can be predicted from it either way.
    float IntegrationDMin_A(const DiffractionExperiment &experiment) {
        if (const auto fixed = experiment.GetBraggIntegrationSettings().GetDMinLimit_A())
            return *fixed;
        const float detector_A = experiment.GetDetectorMaxResolution_A();
        return detector_A > 0.0f ? detector_A : 1.0f;
    }

    // An explicit setting is enforced as given, on every index - it is one number, deliberately, because
    // it exists to bound the work rather than to describe the crystal. Otherwise the cell decides. The
    // online path always carries a value (the broker bootstraps one and the API can change it), so a
    // live acquisition never has its per-frame cost decided by whichever crystal was mounted.
    void ApplyPredictionRange(BraggPredictionSettings &settings, const DiffractionExperiment &experiment,
                              const CrystalLattice &latt) {
        if (const auto fixed = experiment.GetBraggIntegrationSettings().GetMaxHKL()) {
            settings.max_h = settings.max_k = settings.max_l = *fixed;
            return;
        }
        const UnitCell cell = latt.GetUnitCell();
        settings.max_h = MaxIndexForAxis(cell.a, settings.high_res_A);
        settings.max_k = MaxIndexForAxis(cell.b, settings.high_res_A);
        settings.max_l = MaxIndexForAxis(cell.c, settings.high_res_A);
    }
}

IndexAndRefine::IndexAndRefine(const DiffractionExperiment &x, IndexerThreadPool *indexer,
                               bool retain_outcomes, bool real_time)
    : retain_outcomes_(retain_outcomes),
      real_time(real_time),
      experiment(x),
      indexer_(indexer) {
    if (indexer && x.IsRotationIndexing())
        rotation_indexer = std::make_unique<RotationIndexer>(x, *indexer);
    // Only retain the whole-run per-image reflections when a later scaling/merge pass will read them.
    if (retain_outcomes_) {
        integration_outcome.resize(x.GetImageNum());
        outcome_taken.resize(x.GetImageNum(), 0);
    }

}

void IndexAndRefine::RecordIndexerError(std::exception_ptr e) {
    std::lock_guard lock(indexer_error_mutex_);
    if (!first_indexer_error_)
        first_indexer_error_ = e;
    ++indexer_errors_;
}

int64_t IndexAndRefine::GetIndexerErrorCount() const {
    std::lock_guard lock(indexer_error_mutex_);
    return indexer_errors_;
}

void IndexAndRefine::RethrowIndexerError() const {
    std::lock_guard lock(indexer_error_mutex_);
    if (first_indexer_error_)
        std::rethrow_exception(first_indexer_error_);
}

IndexAndRefine::IndexingOutcome IndexAndRefine::DetermineLatticeAndSymmetryRotation(DataMessage &msg,
                                                                                    float spindle_offset_deg) {
    IndexingOutcome outcome(experiment);

    if (!rotation_indexer)
        return outcome;

    const auto result = rotation_indexer->GetLattice();
    if (result.has_value()) {
        // For rotation indexing, indexing rate is calculated only for frames, where "global" rotation indexing solution was found
        msg.indexing_result = false;

        // get rotated lattice
        auto gon = result->axis;
        if (gon) {
            const float angle_deg = gon->GetAngle_deg(msg.number) + gon->GetWedge_deg() / 2.0f + spindle_offset_deg;
            const auto rot_to_image = gon->GetTransformationAngle(-angle_deg);
            outcome.lattice_candidate = result->lattice.Multiply(rot_to_image);

            outcome.extra_lattice_candidates.reserve(result->extra_lattices.size());
            for (const auto &el : result->extra_lattices)
                outcome.extra_lattice_candidates.push_back(el.Multiply(rot_to_image));
        }

        outcome.experiment.BeamX_pxl(result->geom.GetBeamX_pxl())
                .BeamY_pxl(result->geom.GetBeamY_pxl())
                .DetectorDistance_mm(result->geom.GetDetectorDistance_mm())
                .PoniRot1_rad(result->geom.GetPoniRot1_rad())
                .PoniRot2_rad(result->geom.GetPoniRot2_rad())
        .Goniometer(result->axis);
        outcome.symmetry.centering = result->search_result.centering;
        outcome.symmetry.niggli_class = result->search_result.niggli_class;
        outcome.symmetry.crystal_system = result->search_result.system;
        if (const auto &tw = result->twin_overlap) {
            // t is a vector of the lattice, so in a centred cell's basis its coordinates are multiples
            // of 1/2 or 1/3: in sixths they are integers, and the test is then modulo 6n.
            const auto &l = result->lattice;
            outcome.twin_overlap_w = {static_cast<int>(std::lround(6.0f * (tw->t * l.Astar()))),
                                      static_cast<int>(std::lround(6.0f * (tw->t * l.Bstar()))),
                                      static_cast<int>(std::lround(6.0f * (tw->t * l.Cstar())))};
            outcome.twin_overlap_n = 6 * tw->n;
            // The other domain's reflection at the node of h, read in this domain's basis: the index of
            // R^-1 q, q the node, R the rotation from this domain to the other.
            if (tw->rotation) {
                const Coord a[3] = {l.Vec0(), l.Vec1(), l.Vec2()}, as[3] = {l.Astar(), l.Bstar(), l.Cstar()};
                std::array<float, 9> p{};
                for (int i = 0; i < 3; i++)
                    for (int j = 0; j < 3; j++)
                        p[3 * i + j] = (*tw->rotation * a[i]) * as[j];
                outcome.twin_partner = p;
                outcome.twin_domain_share = 1.0f - tw->fraction;
                const auto right = [](const Coord &x, const Coord &y) { return std::abs(angle_deg(x, y) - 90.0f) < 0.5f; };
                for (int i = 0; i < 3; i++)
                    outcome.twin_axis_kept[i] = right(a[i], a[(i + 1) % 3]) && right(a[i], a[(i + 2) % 3]);
            }
        }
    }
    return outcome;
}

IndexerResult IndexAndRefine::RunIndexer(const std::vector<Coord> &recip, FrameIndexerCalls *frame_calls) {
    if (frame_calls)
        for (const auto &[asked, answer] : frame_calls->calls)
            if (asked == recip)
                return answer;
    auto res = indexer_->Run(experiment, recip);
    // A failure says nothing about the list, so it is not an answer to keep.
    if (frame_calls && !res.error)
        frame_calls->calls.emplace_back(recip, res);
    return res;
}

void IndexAndRefine::SetLatticeSeed(int64_t image, std::optional<CrystalLattice> lattice) {
    std::lock_guard lock(lattice_seed_mutex_);
    if (lattice)
        lattice_seed_[image] = *lattice;
    else
        lattice_seed_.erase(image);
}

IndexAndRefine::IndexingOutcome IndexAndRefine::DetermineLatticeAndSymmetry(DataMessage &msg,
                                                                            FrameIndexerCalls *frame_calls) {
    auto indexing_start_time = std::chrono::steady_clock::now();

    IndexingOutcome outcome(experiment);

    // Seed the indexer with the strongest few spots first and escalate to more only if that fails.
    // On flooded / noisy frames (XFEL, ice) a lean high-quality seed finds the lattice far more
    // reliably than the full spot list, whose many spurious peaks derail the search; on clean frames
    // the lean seed already works, so nothing is lost. The FULL spot list is still used for geometry
    // refinement and integration downstream, so higher-resolution accuracy is preserved. Cost is
    // ~1 indexer call on frames that index cleanly, up to 3 only on the hard ones. msg.spots is
    // already ordered non-ice-first, strongest-first (FilterSpotsByCount), so the prefix IS the seed.
    const float idx_tol = experiment.GetIndexingSettings().GetTolerance();
    const float idx_tol_sq = idx_tol * idx_tol;
    // A spot counts only where the lattice centring allows its index. FFBIDX returns the given
    // conventional cell, where the centring holds; a de-novo indexer returns a reduced primitive cell,
    // where there is none to apply.
    const auto seed_algorithm = experiment.GetIndexingAlgorithm();
    const char seed_centering = (seed_algorithm == IndexingAlgorithmEnum::FFBIDX) ? experiment.GetCentering() : 'P';
    constexpr float SEED_STOP_FRACTION = 0.9f;   // seed explained this well -> stop escalating
    IndexerResult indexer_result;
    std::optional<float> spindle_blind_fraction;
    bool any_executed = false;
    float best_frac = -1.0f;
    // Read per call rather than cached at construction: the run measures for itself whether the
    // crystal has ice, and that verdict lands after this object is built.
    const bool index_ice_rings = experiment.GetIndexingSettings().GetIndexIceRings();
    // Read per call, for the same reason: a beam-centre hypothesis moves the geometry after this
    // object is built, and a spot mapped into reciprocal space through the centre the run started at
    // is not the spot the trial centre sees. Held at construction, this scored every beam-centre
    // hypothesis against the file's geometry - which is why a centre once scored 42/60 as a trial and
    // 5/60 when the same value was given on the command line.
    const DiffractionGeometry geom = experiment.GetDiffractionGeometry();
    std::optional<CrystalLattice> seed;
    {
        std::lock_guard lock(lattice_seed_mutex_);
        if (const auto it = lattice_seed_.find(msg.number); it != lattice_seed_.end())
            seed = it->second;
    }
    if (seed) {
        indexer_result.lattice = {*seed};
        any_executed = true;
    } else if (frame_calls && frame_calls->lattice_found) {
        indexer_result = *frame_calls->lattice_found;
        spindle_blind_fraction = indexer_result.spindle_blind_fraction;
        any_executed = true;
    } else for (size_t seed_cap : {size_t{30}, size_t{80}, std::numeric_limits<size_t>::max()}) {
        std::vector<Coord> recip;
        recip.reserve(std::min<size_t>(seed_cap, msg.spots.size()));
        for (const auto &i: msg.spots) {
            if (index_ice_rings || !i.ice_ring) {
                recip.push_back(i.ReciprocalCoord(geom));
                if (recip.size() >= seed_cap)
                    break;
            }
        }
        auto res = RunIndexer(recip, frame_calls);
        if (res.error)
            RecordIndexerError(res.error);
        any_executed |= res.executed;
        // Kept from whichever run could measure it - the largest seed that answered - rather than from
        // the run whose lattice won: the severity describes the frame's lattice rows, not the cell that
        // closed on them, so a frame that indexed nothing still has one. When the escalation never
        // leaves a seed below the score's spot floor it stays absent here, and the severity-only pass
        // after the loop supplies it instead.
        if (res.spindle_blind_fraction)
            spindle_blind_fraction = res.spindle_blind_fraction;
        if (!res.lattice.empty()) {
            // Keep the seed the lattice explains the largest FRACTION of: a lean clean seed a good
            // lattice indexes almost fully beats a flooded seed it fits only in small part. This
            // auto-selects the lean seed on noisy frames (XFEL) and the full seed where the extra spots
            // are real signal (weak synchrotron) -- no per-dataset setting.
            const Coord a = res.lattice[0].Vec0(), b = res.lattice[0].Vec1(), c = res.lattice[0].Vec2();
            int n = 0;
            for (const auto &q : recip) {
                const float hf = q * a, kf = q * b, lf = q * c;
                // std::rint, not std::round: rounding half away from zero has to be a libm call, half to
                // even is inlined. Only the squared residual is used, and the rules can differ only at an
                // exact .5, where either leaves |frac| = 0.5 - so the count is the same either way.
                const float dh = hf - std::rint(hf), dk = kf - std::rint(kf), dl = lf - std::rint(lf);
                if (dh * dh + dk * dk + dl * dl < idx_tol_sq
                    && (seed_centering == 'P' || !systematic_absence(static_cast<int>(std::rint(hf)),
                                                                     static_cast<int>(std::rint(kf)),
                                                                     static_cast<int>(std::rint(lf)),
                                                                     seed_centering)))
                    ++n;
            }
            const float frac = recip.empty() ? 0.0f : static_cast<float>(n) / recip.size();
            if (frac > best_frac) { best_frac = frac; indexer_result = std::move(res); }
            // A lattice that already explains nearly the whole seed is kept whatever a larger seed
            // returns: the winner is the highest explained FRACTION, and adding weaker spots almost
            // always lowers it. Stop here - this is what keeps clean frames at one indexer call.
            if (frac >= SEED_STOP_FRACTION)
                break;
        }
        if (recip.size() < seed_cap)   // already fed every available spot; a larger cap won't add any
            break;
    }

    if (frame_calls && !frame_calls->lattice_found)
        frame_calls->searched = indexer_result;

    if (any_executed)
        msg.indexing_result = false;

    // The severity's spot floor (SPINDLE_MIN_SPOTS) was calibrated on a frame's whole spot list,
    // but the escalation stops at the leanest seed that indexes - 30 spots on precisely the clean
    // frames a grid scan produces - so riding on the indexing seed left the score absent exactly
    // where automation most needs it, and absence maps to "engage" (see SpindleBlindFraction.h).
    // Decouple the two: when no escalation pass could answer, spend one severity-only row pass over
    // the full spot list (no reduction, no refinement); where that path does not exist - an indexer
    // without a row search - or refuses, read the severity off the rows of the winning lattice,
    // which any indexer produces.
    if (!spindle_blind_fraction && experiment.GetGoniometer().has_value()) {
        std::vector<Coord> recip;
        recip.reserve(std::min<size_t>(msg.spots.size(), FFT_MAX_SPOTS));
        for (const auto &i : msg.spots) {
            if (index_ice_rings || !i.ice_ring) {
                recip.push_back(i.ReciprocalCoord(geom));
                if (recip.size() >= FFT_MAX_SPOTS)
                    break;
            }
        }
        if (recip.size() >= SPINDLE_MIN_SPOTS) {
            const auto algorithm = experiment.GetIndexingAlgorithm();
            if (algorithm == IndexingAlgorithmEnum::FFT || algorithm == IndexingAlgorithmEnum::FFTW) {
                const auto res = indexer_->Run(experiment, recip, /*severity_only=*/true);
                if (res.error)
                    RecordIndexerError(res.error);
                spindle_blind_fraction = res.spindle_blind_fraction;
            }
            if (!spindle_blind_fraction && !indexer_result.lattice.empty()) {
                const float theta_max_deg = SpindleThetaMax_deg(experiment.GetWavelength_A(),
                                                                experiment.GetDetectorMaxResolution_A());
                if (const auto severity = SpindleBlindFractionFromLattice(
                        indexer_result.lattice.front(), experiment.GetGoniometer()->GetAxis(),
                        theta_max_deg))
                    spindle_blind_fraction = severity->score;
            }
        }
    }

    msg.spindle_blind_fraction = spindle_blind_fraction;

    if (!indexer_result.lattice.empty()) {
        auto latt = indexer_result.lattice[0];
        if (latt.CalcVolume() > 1.0) {
            auto sg = experiment.GetGemmiSpaceGroup();
            const auto algorithm = experiment.GetIndexingAlgorithm();
            const bool de_novo = (algorithm == IndexingAlgorithmEnum::FFT
                                  || algorithm == IndexingAlgorithmEnum::FFTW);

            // If space group and cell provided => enforce that symmetry in refinement.
            // If not => detect the symmetry from the lattice.
            if (sg && experiment.GetUnitCell()) {
                outcome.symmetry = LatticeMessage{
                    .centering = sg->centring_type(),
                    .niggli_class = 0,
                    .crystal_system = sg->crystal_system()
                };
                // Place every frame's cell in ONE consistent setting for the whole dataset:
                // mixed axis orders (e.g. [78,78,38] vs [38,78,78]) index the same reflection
                // as different HKLs and cannot be merged. LatticeSearch gives the conventional
                // setting when its detected symmetry agrees with the user's space group. On
                // noisy frames it can instead pick an alternative Bravais setting (e.g. the
                // sqrt2 C-centred description of a primitive tetragonal cell,
                // [78,78,38]->[110,111,38]); there:
                //   - FFBIDX already returns the reference setting (c-last), consistent with the
                //     conventional frames, so its raw lattice is safe -> use it (FFBIDX neutral);
                //   - de-novo indexers (FFT/FFTW) return a Niggli-primitive cell with a DIFFERENT
                //     axis order (c-first) that would corrupt the merge -> reject the frame.
                // niggli_class is left unassigned (0): it needs the primitive cell incl.
                // centering, which LatticeSearch cannot recover from a (possibly centred, e.g.
                // C2) user cell. A proper primitive-cell indexing path (CrystFEL-style) is deferred.
                // A lattice FFBIDX returned on the given cell is already on its axes; LatticeSearch's
                // conventional choice is only one of the descriptions of it, and on a cell with a
                // near-symmetry (a monoclinic one whose a+c is nearly as long as a) it picks the other
                // one on half the frames, which the merge then has to tell apart again.
                const auto settings = experiment.GetIndexingSettings();
                auto sym_result = LatticeSearch(latt);
                if (!de_novo && latt.GetUnitCell().is_close(*experiment.GetUnitCell(),
                                                            settings.GetUnitCellDistTolerance(),
                                                            settings.GetUnitCellAngleTolerance_deg()))
                    outcome.lattice_candidate = latt;
                else if (sym_result.system == sg->crystal_system())
                    outcome.lattice_candidate = sym_result.conventional;
                else if (!de_novo)
                    outcome.lattice_candidate = latt;
                // else: de-novo + symmetry mismatch -> leave unset, frame is not indexed
            } else if (!de_novo && experiment.GetUnitCell()
                       && latt.GetUnitCell().is_close(*experiment.GetUnitCell(),
                                                      experiment.GetIndexingSettings().GetUnitCellDistTolerance(),
                                                      experiment.GetIndexingSettings().GetUnitCellAngleTolerance_deg())) {
                // A cell with no space group: FFBIDX returned the lattice on the given cell's axes, and
                // it stays on them, so that every frame is in one setting. Nothing is known of the
                // symmetry, so it is refined with every angle free.
                outcome.symmetry = LatticeMessage{
                    .centering = 'P',
                    .niggli_class = 0,
                    .crystal_system = gemmi::CrystalSystem::Triclinic
                };
                outcome.lattice_candidate = latt;
            } else {
                // A space group given without a cell still names the lattice's class (LatticeSearchForGroup).
                const auto fixed = sg ? LatticeSearchForGroup(latt, *sg) : std::nullopt;
                const auto sym_result = fixed ? *fixed : LatticeSearch(latt);
                outcome.symmetry = LatticeMessage{
                    .centering = sym_result.centering,
                    .niggli_class = sym_result.niggli_class,
                    .crystal_system = sym_result.system
                };
                outcome.lattice_candidate = sym_result.conventional;
            }

            // Multi-lattice search for stills: store rotations that map the reference
            // lattice to each accepted extra lattice. Candidates are materialized later
            // in RefineGeometryIfNeeded so they're rooted in the refined (and, for
            // monoclinic, reordered) main lattice.
            if (outcome.lattice_candidate && indexer_result.lattice.size() > 1) {
                auto ml_latt = MultiLatticeSearch(indexer_result.lattice);
                for (auto &ml : ml_latt) {
                    if (outcome.extra_lattice_rotations.size() >= experiment.GetIndexingSettings().GetMaxExtraLattices())
                        break;
                    outcome.extra_lattice_rotations.push_back(ml.rotation_vector);
                    RotMatrix rot(ml.rotation_vector.Length(), ml.rotation_vector.Normalize());
                    outcome.extra_lattice_candidates.push_back(outcome.lattice_candidate->Multiply(rot));
                }
            }

        }
    }

    auto indexing_end_time = std::chrono::steady_clock::now();
    msg.indexing_time_s = std::chrono::duration<float>(indexing_end_time - indexing_start_time).count();

    return outcome;
}

namespace {
// Count spots whose fractional Miller index falls within the indexing tolerance of an integer for a
// given lattice + geometry - the "how well does this model explain the spots" score used by -r multi.
int CountIndexedSpots(const DiffractionGeometry &geom, const CrystalLattice &latt,
                      const std::vector<SpotToSave> &spots, float tol_sq) {
    const Coord a = latt.Vec0(), b = latt.Vec1(), c = latt.Vec2();
    int n = 0;
    for (const auto &s : spots) {
        const Coord recip = s.ReciprocalCoord(geom);
        const float hf = recip * a, kf = recip * b, lf = recip * c;
        // std::rint rather than std::round - only the squared residual is used, so the tie rule cannot
        // change the count (see DetermineLatticeAndSymmetry).
        const float dh = hf - std::rint(hf), dk = kf - std::rint(kf), dl = lf - std::rint(lf);
        if (dh * dh + dk * dk + dl * dl < tol_sq) ++n;
    }
    return n;
}

// The three real-space vectors of a lattice as the columns of a matrix.
Eigen::Matrix3d LatticeMatrix(const CrystalLattice &l) {
    Eigen::Matrix3d m;
    const Coord v[3] = {l.Vec0(), l.Vec1(), l.Vec2()};
    for (int i = 0; i < 3; i++)
        m.col(i) << v[i].x, v[i].y, v[i].z;
    return m;
}

// The rotation that brings the vectors of `from` closest to those of `to` (least squares, Kabsch). Where
// the two have the same metric it is the rotation between them; where they do not - the sweep's lattice and
// the same lattice in the metric a per-frame fit holds it to - it is the orientation that fits best, and the
// strain between them is left out of it.
Eigen::Matrix3d BestRotation(const CrystalLattice &from, const CrystalLattice &to) {
    const Eigen::JacobiSVD<Eigen::Matrix3d> svd(LatticeMatrix(from) * LatticeMatrix(to).transpose(),
                                                Eigen::ComputeFullU | Eigen::ComputeFullV);
    Eigen::Matrix3d d = Eigen::Matrix3d::Identity();
    d(2, 2) = (svd.matrixV() * svd.matrixU().transpose()).determinant() < 0 ? -1.0 : 1.0;
    return svd.matrixV() * d * svd.matrixU().transpose();
}

CrystalLattice Rotated(const CrystalLattice &l, const Eigen::Matrix3d &r) {
    const Eigen::Matrix3d m = r * LatticeMatrix(l);
    return {Coord(m(0, 0), m(1, 0), m(2, 0)), Coord(m(0, 1), m(1, 1), m(2, 1)), Coord(m(0, 2), m(1, 2), m(2, 2))};
}

// One rotation frame refined through the back-rotating form of XtalOptimizer, the spindle given: the lattice
// (and the restraint's centre) is turned back to the sweep's zero angle, refined against the frame's spots
// back-rotated by the frame's own angle, and turned forward again - the identity on the orientation - but
// with the axis known the fit holds the beam centre's spindle-parallel component to the start with the
// restraint XtalOptimizer applies over a sweep. Over a sweep that component is a gauge; on one frame it
// nearly is, trading against the crystal's orientation, and a frame with few spots spends its freedom there.
bool XtalOptimizerOnSpindle(XtalOptimizerData &data, const std::vector<SpotToSave> &spots, int64_t frame,
                            const GoniometerAxis &gon) {
    const float angle_deg = gon.GetAngle_deg(frame) + gon.GetWedge_deg() / 2.0f;
    XtalOptimizerData d = data;
    d.axis = GoniometerAxis(gon.GetName(), gon.GetAngle_deg(frame), gon.GetIncrement_deg(), gon.GetAxis(),
                            gon.GetHelicalStep()).ScreeningWedge(gon.GetScreeningWedge());
    d.latt = data.latt.Multiply(gon.GetTransformationAngle(angle_deg));
    if (data.prior_lattice)
        d.prior_lattice = data.prior_lattice->Multiply(gon.GetTransformationAngle(angle_deg));
    if (!XtalOptimizer(d, std::span(&spots, 1)))
        return false;
    data.geom = d.geom;
    data.beam_corr_x = d.beam_corr_x;
    data.beam_corr_y = d.beam_corr_y;
    data.fit_residual_var = d.fit_residual_var;
    data.latt = d.latt.Multiply(gon.GetTransformationAngle(-angle_deg));
    return true;
}
}   // namespace

void IndexAndRefine::RefineGeometryIfNeeded(DataMessage &msg, IndexAndRefine::IndexingOutcome &outcome,
                                            bool integrating) {
    if (!outcome.lattice_candidate)
        return;

    auto start_time = std::chrono::steady_clock::now();

    XtalOptimizerData data{
        .geom = outcome.experiment.GetDiffractionGeometry(),
        .latt = *outcome.lattice_candidate,
        .crystal_system = outcome.symmetry.crystal_system,
        .min_spots = experiment.GetIndexingSettings().GetViableCellMinSpots(),
        // Match the [30,150] deg bound the indexers already use (FFBIDXIndexer, FFT settings):
        // the struct default [60,120] clamps a monoclinic beta outside that window (e.g. a C2
        // beta near 132 deg) to the boundary, corrupting the per-frame cell refinement.
        .min_angle_deg = 30.0f,
        .max_angle_deg = 150.0f,
        .refine_beam_center = true,
        .refine_detector_angles = false,
        .refine_unit_cell = !experiment.IsRotationIndexing(),
        // The whole spot list is passed below, not the indexed subset, so on weak images most of what
        // enters the fit at the loose first tolerance is arbitrarily indexed noise. Weight every spot by
        // how strong it is for its resolution so those contribute without dragging the orientation.
        .weight_spots_by_confidence = true,
        // Online: 40 ms is the real budget per image, so the wall clock is the right bound even though
        // it makes the answer depend on machine load. Offline: bound the same refinement by iterations
        // instead, so reprocessing the same file twice gives the same lattice.
        .max_time = 0.04,
        .max_iterations = real_time ? 0 : OFFLINE_REFINE_ITERATIONS
    };

    // This refinement holds one frame, so it deliberately does not back-rotate - the frame's angle is
    // a gauge the orientation block absorbs, and no `axis` is passed above. The spots on that frame
    // still diffracted at different angles across the exposure, though, and that spread does not go
    // away with the gauge: hand the rocking geometry over so the acceptance gate can profile it out.
    if (const auto &gon = experiment.GetGoniometer(); gon.has_value() && gon->IsScanning()) {
        data.rocking_spindle = gon->GetAxis();
        data.rocking_wedge_deg = gon->GetWedge_deg();
    }

    if (outcome.symmetry.crystal_system == gemmi::CrystalSystem::Trigonal)
        data.crystal_system = gemmi::CrystalSystem::Hexagonal;

    const bool rotation_integration = integrating && experiment.IsRotationIndexing();
    // Restrained: the integrated rotation frames of the passes after the geometry pre-pass, once the run
    // has its prior (SetRefinementPrior). Every other frame - the pre-pass's included - keeps the plain
    // per-frame fit, so the pre-pass measures the frames, and decides everything it decides (beam centre,
    // metric symmetry, post-refinement, the prior's own widths), exactly as without the restraint.
    const bool restrained_frame = rotation_integration && refinement_prior_.has_value();
    const CrystalLattice start_lattice = data.latt;
    const float start_beam_x = data.geom.GetBeamX_pxl(), start_beam_y = data.geom.GetBeamY_pxl();
    switch (experiment.GetIndexingSettings().GetGeomRefinementAlgorithm()) {
        case GeomRefinementAlgorithmEnum::None:
            break;
        case GeomRefinementAlgorithmEnum::OrientationOnly:
            XtalOptimizerRotationOnly(data, msg.spots, 0.2);
            XtalOptimizerRotationOnly(data, msg.spots, 0.1);
            XtalOptimizerRotationOnly(data, msg.spots, 0.05);
            break;
        case GeomRefinementAlgorithmEnum::BeamCenter: {
            const XtalOptimizerData start = data;
            // A restrained frame is refined about the spindle (XtalOptimizerOnSpindle), both fits.
            const auto fit = [&](XtalOptimizerData &d) {
                return restrained_frame
                       ? XtalOptimizerOnSpindle(d, msg.spots, msg.number, *experiment.GetGoniometer())
                       : XtalOptimizer(d, msg.spots);
            };
            bool refined = fit(data);
            // Rotation, once the run has its prior (SetRefinementPrior): the same fit again from the start,
            // with a Gaussian restraint on how far the frame moves from the sweep's geometry, weighed against
            // the frame's own spots at the residual scale the free fit just found. A frame with few or noisy
            // spots then stays near the sweep and a well determined one follows a crystal that moves
            // (empirical Bayes: the widths are the run's, the evidence each frame's own).
            if (refined && restrained_frame) {
                const double sigma_res = std::sqrt(data.fit_residual_var);
                XtalOptimizerData restrained = start;
                // The restraint's centre is the sweep's orientation in the metric the fit holds: the free
                // fit's lattice turned to sit closest to the sweep's. Where the sweep's lattice has a metric
                // of its own (a free cell a few tenths of a degree off cubic, held cubic), no orientation of
                // the held cell reproduces it, and the angle by which the best one still misses its vectors
                // is how far each frame must be free to turn to fit its own part of the sweep - the prior is
                // never narrower than that, or it pulls every frame off its fit along the strain.
                restrained.latt = Rotated(data.latt, BestRotation(data.latt, start.latt));
                restrained.prior_lattice = restrained.latt;
                double misfit_rad = 0.0;
                const Coord held[3] = {restrained.latt.Vec0(), restrained.latt.Vec1(), restrained.latt.Vec2()};
                const Coord sweep[3] = {start.latt.Vec0(), start.latt.Vec1(), start.latt.Vec2()};
                for (int i = 0; i < 3; i++)
                    misfit_rad = std::max(misfit_rad, static_cast<double>((held[i] - sweep[i]).Length()
                                                                          / sweep[i].Length()));
                restrained.prior_beam_x = start.geom.GetBeamX_pxl();
                restrained.prior_beam_y = start.geom.GetBeamY_pxl();
                restrained.orientation_prior_weight = sigma_res / std::max(refinement_prior_->orientation_rad, misfit_rad);
                restrained.beam_prior_weight = sigma_res / refinement_prior_->beam_px;
                refined = fit(restrained);
                data = refined ? restrained : start;
            }
            if (refined) {
                outcome.experiment.BeamX_pxl(data.geom.GetBeamX_pxl())
                        .BeamY_pxl(data.geom.GetBeamY_pxl());
                outcome.beam_center_updated = true;
            }
            break;
        }
        case GeomRefinementAlgorithmEnum::Flex: {
            // Try all three refinements per image and keep whichever indexes the most spots. Beam+cell
            // refinement helps some stills but diverges on sparse spot lists (few spots, long axes),
            // where it pushes a good lattice out of tolerance; scoring by indexed-spot count lets each
            // image fall back to orientation-only or no refinement when refinement would hurt. Ties
            // prefer less refinement (strict >, not >=) to avoid overfitting.
            const float tol = experiment.GetIndexingSettings().GetTolerance();
            const float tol_sq = tol * tol;

            XtalOptimizerData d_none = data;
            XtalOptimizerData d_orient = data;
            XtalOptimizerRotationOnly(d_orient, msg.spots, 0.2);
            XtalOptimizerRotationOnly(d_orient, msg.spots, 0.1);
            XtalOptimizerRotationOnly(d_orient, msg.spots, 0.05);
            XtalOptimizerData d_beam = data;
            const bool beam_ok = XtalOptimizer(d_beam, msg.spots);

            const int s_none = CountIndexedSpots(d_none.geom, d_none.latt, msg.spots, tol_sq);
            const int s_orient = CountIndexedSpots(d_orient.geom, d_orient.latt, msg.spots, tol_sq);
            const int s_beam = beam_ok ? CountIndexedSpots(d_beam.geom, d_beam.latt, msg.spots, tol_sq) : -1;

            if (s_beam > s_none && s_beam > s_orient) {
                data = d_beam;
                outcome.experiment.BeamX_pxl(data.geom.GetBeamX_pxl())
                        .BeamY_pxl(data.geom.GetBeamY_pxl());
                outcome.beam_center_updated = true;
            } else if (s_orient > s_none) {
                data = d_orient;
            } else {
                data = d_none;
            }
            break;
        }
    }

    outcome.lattice_candidate = data.latt;

    // The cell is held on rotation, so the refined vectors are the sweep's turned by one rotation R - the
    // rotation alone (BestRotation): where the sweep's lattice is not in the metric the fit holds, the
    // strain between the two is not a shift of the frame. Only a frame whose fit succeeded measured
    // anything: one that failed keeps the sweep's geometry, and counted as a zero shift it would pull
    // the prior toward a clamp on a run where many frames are too sparse to fit.
    if (rotation_integration && collect_frame_refinement_ && outcome.beam_center_updated) {
        const Eigen::AngleAxisd aa(BestRotation(start_lattice, data.latt));
        const Eigen::Vector3d w = aa.angle() * aa.axis();
        const FrameRefinement r{.rotation = Coord(w.x(), w.y(), w.z()),
                                .beam_dx = data.geom.GetBeamX_pxl() - start_beam_x,
                                .beam_dy = data.geom.GetBeamY_pxl() - start_beam_y};
        const std::unique_lock ul(frame_refinement_mutex_);
        frame_refinement_.insert_or_assign(msg.number, r);
    }

    if (outcome.symmetry.crystal_system == gemmi::CrystalSystem::Monoclinic)
        outcome.lattice_candidate->ReorderMonoclinic();

    // Rebuild extra-lattice candidates from the refined (and possibly reordered) main
    // lattice so they share its cell and obtuse-beta convention.
    if (!outcome.extra_lattice_rotations.empty()) {
        outcome.extra_lattice_candidates.clear();
        outcome.extra_lattice_candidates.reserve(outcome.extra_lattice_rotations.size());
        for (const auto &rv : outcome.extra_lattice_rotations) {
            RotMatrix rot(rv.Length(), rv.Normalize());
            outcome.extra_lattice_candidates.push_back(outcome.lattice_candidate->Multiply(rot));
        }
    }

    // Quick orientation-only refinement of extra lattices (stills path).
    // Cell, beam center, detector geometry are taken from the first lattice.
    if (!experiment.IsRotationIndexing() && !outcome.extra_lattice_candidates.empty()) {
        for (auto &el : outcome.extra_lattice_candidates) {
            XtalOptimizerData data_extra{
                .geom = data.geom,
                .latt = el,
                .crystal_system = data.crystal_system,
                .min_spots = experiment.GetIndexingSettings().GetViableCellMinSpots(),
                .refine_beam_center = false,
                .refine_detector_angles = false,
                .refine_unit_cell = false,
                .refine_rotation_axis = false,
                .index_ice_rings = experiment.GetIndexingSettings().GetIndexIceRings(),
                .max_time = 0.02,
                .max_iterations = real_time ? 0 : OFFLINE_REFINE_ITERATIONS / 2
            };
            XtalOptimizerRotationOnly(data_extra, msg.spots, 0.1);
            el = data_extra.latt;
        }
    }

    if (outcome.beam_center_updated) {
        msg.beam_corr_x = data.beam_corr_x;
        msg.beam_corr_y = data.beam_corr_y;
    }

    auto end_time = std::chrono::steady_clock::now();
    msg.refinement_time_s = std::chrono::duration_cast<std::chrono::duration<double>>(end_time - start_time).count();
}

void IndexAndRefine::QuickPredictAndIntegrate(DataMessage &msg,
                                              const SpotFindingSettings &spot_finding_settings,
                                              BraggPrediction &prediction,
                                              const BraggIntegrateFn &integrate,
                                              const IndexAndRefine::IndexingOutcome &outcome,
                                              const BraggIntegrateFn &probe_integrate) {
    if (!outcome.lattice_candidate)
        return;


    CrystalLattice latt = outcome.lattice_candidate.value();

    // Prediction uses each frame's OWN mosaicity/profile_radius (image-local). We deliberately do NOT
    // smooth them here with a running moving average: it averaged the last N *processed* frames, whose
    // order under the parallel per-image loop is thread-arrival order, making the predicted rocking
    // width - and hence which reflections are integrated - non-deterministic run-to-run. Prediction only
    // decides membership (a reflection on the cutoff contributes ~nothing), so the per-frame value is
    // fine here. The mosaicity smoothing that actually matters - keeping the partialities of one rocking
    // event consistent so they tile the curve and sum toward 1 - is done deterministically in frame
    // order before the 3D combine (RotationScaleMerge), where partiality is recomputed from it.

    float ewald_dist_cutoff = 0.001f;
    if (msg.profile_radius)
        ewald_dist_cutoff = msg.profile_radius.value() * 2.0f;

    if (experiment.GetBraggIntegrationSettings().GetFixedProfileRadius_recipA())
        ewald_dist_cutoff = experiment.GetBraggIntegrationSettings().GetFixedProfileRadius_recipA().value() * 3.0f;

    float wedge_deg = 0.0f;
    // The rocking width, when this frame has one. A frame too sparse to fit its own (and, on rotation,
    // one integrated purely from the sweep's lattice) predicts with the default below, but must NOT
    // report that default onward: RotationScaleMerge averages the reported values in frame order to
    // recompute every partiality, and a placeholder entered there is read as a measurement.
    std::optional<float> mos_measured;
    // The width the PREDICTION window opens to, which is a different question from the width the
    // partiality divides by. Prediction only decides membership, and a reflection just inside a
    // generous window arrives with a partiality near zero and is weighted accordingly, so erring wide
    // there is close to free (measured: a 28% wider window moves the merged statistics by under half a
    // percent). The divisor is not free - it multiplies every partial - so it must stay on the width
    // this frame actually measured.
    std::optional<float> mos_predict;

    if (experiment.GetGoniometer().has_value()) {
        // Full oscillation wedge of one frame; BraggPredictionRot halves it to the +/- half-wedge of the
        // partiality erf pair (Kabsch). Passing the full increment gives a half-wedge of increment/2 -
        // matching ScaleOnTheFly's RotationPartiality, so the predicted partiality is used directly there.
        wedge_deg = experiment.GetGoniometer()->GetWedge_deg();

        if (msg.mosaicity_deg)
            mos_measured = msg.mosaicity_deg.value();
        // Second pass of the rotation two-pass: widen the prediction to the frame-order-smoothed mosaicity
        // that RotationScaleMerge fitted in the first pass. Take the MAX with this frame's own estimate so
        // prediction is never NARROWER than the first pass - a too-narrow smoothed value would otherwise drop
        // reflections and collapse the multiplicity. (A wider value only helps prediction cover the spot.)
        if (msg.number >= 0 && msg.number < static_cast<int64_t>(prediction_mosaicity_override_.size())
            && std::isfinite(prediction_mosaicity_override_[msg.number])
            && prediction_mosaicity_override_[msg.number] > 0.0f)
            mos_predict = std::max(mos_measured.value_or(0.0f), prediction_mosaicity_override_[msg.number]);
    }
    float mos_deg = mos_predict.value_or(mos_measured.value_or(0.1f));
    if (const auto forced_pred = experiment.GetBraggIntegrationSettings().GetForcedPredictionMosaicity_deg())
        mos_deg = *forced_pred;

    IntegrationOutcome i_outcome{
        .geom = outcome.experiment.GetDiffractionGeometry(),
        .latt = latt,
        .mosaicity_deg = mos_measured,
        .image_scale_cc = msg.image_scale_cc,
    };

    BraggPredictionSettings settings_prediction{
        .high_res_A = IntegrationDMin_A(experiment),
        .ewald_dist_cutoff = ewald_dist_cutoff,
        // Centering is a hypothesis to confirm, not assume: with no user-fixed space group, predict
        // in P so the centering-absent reflections are integrated and the space-group search can
        // confirm or disprove centering (and catch a missed superstructure). A user-fixed space
        // group is trusted, so reject its absences here - unless this pass measures geometry and
        // discards its intensities (predict_all_centring_nodes_), where the absences only halve the
        // events the geometry is fitted from.
        .centering = experiment.GetGemmiSpaceGroup().has_value() && !predict_all_centring_nodes_
                     ? outcome.symmetry.centering : 'P',
        .wedge_deg = std::fabs(wedge_deg),
        .mosaicity_deg = std::fabs(mos_deg),
        // FWHM -> sigma; 0 when monochromatic, leaving the prediction unchanged.
        .bandwidth_sigma = experiment.GetBandwidthFWHM().value_or(0.0f) / 2.3548f,
    };
    ApplyPredictionRange(settings_prediction, experiment, latt);
    prediction_centring_ = settings_prediction.centering;
    if (stills_window_ && !experiment.GetGoniometer().has_value()) {
        settings_prediction.window_c0 = stills_window_->c0;
        settings_prediction.window_ang = stills_window_->ang;
        settings_prediction.window_bw = stills_window_->bw;
        settings_prediction.window_q_scale = stills_window_->q_scale;
        settings_prediction.window_radial = stills_window_->radial;
    }

    // Online is bounded by what the image-buffer slot can carry, offline by the prediction limit; both
    // come from BraggPrediction so the cap, the prediction and the transport headroom cannot drift.
    // The predictor applies it, so what is over the cap is never integrated.
    prediction.output_limit = real_time ? BraggPrediction::kOnlineMaxReflections
                                        : BraggPrediction::kPredictionOutput;

    // Predict, then integrate with the selected integrator (box-sum or profile-fit).
    auto pred_start_time = std::chrono::steady_clock::now();
    auto nrefl = prediction.Calc(outcome.experiment, latt, settings_prediction);
    auto pred_end_time = std::chrono::steady_clock::now();
    msg.bragg_prediction_time_s = std::chrono::duration<float>(pred_end_time - pred_start_time).count();

    // The engine picks box-sum vs profile-fit internally from the experiment's IntegratorMode; the
    // caller's callback binds it to the right image (GPU-resident buffer, host buffer, or the assembled
    // FPGA image read straight on the CPU).
    auto integration_start_time = std::chrono::steady_clock::now();
    std::vector<Reflection> integrated = integrate(prediction.GetReflections(), nrefl, msg.number);
    if (const int n = outcome.twin_overlap_n; n > 0) {
        const auto &w = outcome.twin_overlap_w;
        const auto &p = outcome.twin_partner;
        // Kept only where the coincidence is exact: a twin by reticular PSEUDO-merohedry puts the
        // other domain's node beside this one's rather than on it, by an offset that grows with the
        // index, so a partner that rounds to the reflection itself proves nothing in general. Along an
        // axis perpendicular to the other two it does - the twin takes that axis onto itself or its
        // reverse exactly - and those are the rows a screw is read on.
        const auto exact = [&](const Reflection &r) {
            const int i_axis = r.h != 0 ? 0 : r.k != 0 ? 1 : 2;
            const bool axial = (r.h != 0) + (r.k != 0) + (r.l != 0) == 1;
            if (!p || !axial || !outcome.twin_axis_kept[i_axis])
                return false;
            const auto row = [&](int i) {
                return std::lround((*p)[3 * i] * r.h + (*p)[3 * i + 1] * r.k + (*p)[3 * i + 2] * r.l);
            };
            const long h = row(0), k = row(1), l = row(2);
            return (h == r.h && k == r.k && l == r.l) || (h == -r.h && k == -r.k && l == -r.l);
        };
        std::erase_if(integrated, [&](const Reflection &r) {
            return (r.h * w[0] + r.k * w[1] + r.l * w[2]) % n == 0 && !exact(r);
        });
        // Such a reflection holds the whole crystal's intensity, every other one this domain's share of
        // it: scaled by that share, it is on the others' scale.
        for (auto &r : integrated)
            if ((r.h * w[0] + r.k * w[1] + r.l * w[2]) % n == 0) {
                r.I *= outcome.twin_domain_share;
                r.sigma *= outcome.twin_domain_share;
                r.var_bkg *= outcome.twin_domain_share * outcome.twin_domain_share;
            }
    }
    msg.integrated_reflections = integrated.size();
    auto integration_end_time = std::chrono::steady_clock::now();
    msg.integration_time_s = std::chrono::duration<float>(integration_end_time - integration_start_time).count();

    CalcISigmaAndWilsonBFactor(msg, integrated);

    ScaleImage(msg, integrated, i_outcome.latt);

    // Copy reflections to outgoing message
    if (keep_reflections_in_message_)
        msg.reflections.assign(integrated.begin(), integrated.end());

    // Persist the per-image result for the whole-run scaling/merge pass, unless the caller opted out
    // (viewer interactive use only needs the current image, returned above via msg). A retained outcome is
    // kept in the pass's arena (see ReflectionArena), not beside the worker's other allocations: a still's
    // as the compact store (StillReflection), and as the full reflections too only where the pass asked.
    if (retain_outcomes_) {
        const bool still = !experiment.IsRotationIndexing();
        if (!still || retain_full_reflections_)
            i_outcome.reflections = ReflectionVector(integrated.begin(), integrated.end(),
                                                     ArenaAllocator<Reflection>(&reflection_arena));
        if (still) {
            i_outcome.stills = StillVector(ArenaAllocator<StillReflection>(&reflection_arena));
            i_outcome.stills.reserve(integrated.size());
            for (const auto &r : integrated)
                i_outcome.stills.push_back(Pack(r));
        }
        const std::unique_lock ul(reflections_mutex);
        integration_outcome[msg.number] = std::move(i_outcome);
    }

    if (probe_integrate && std::binary_search(supercell_probe_frames_.begin(), supercell_probe_frames_.end(),
                                              msg.number))
        ProbeSupercellFrame(msg, prediction, probe_integrate, outcome, settings_prediction);
}

CrystalLattice DoubledLattice(const CrystalLattice &primitive, const std::array<int, 3> &parity) {
    const Coord v[3] = {primitive.Vec0(), primitive.Vec1(), primitive.Vec2()};
    const int i = parity[0] ? 0 : parity[1] ? 1 : 2;
    Coord t[3];
    for (int j = 0; j < 3; j++)
        t[j] = j == i ? v[i] * 2.0f : v[j] + v[i] * static_cast<float>(parity[j]);
    return {t[0], t[1], t[2]};
}

SupercellProbeFit FitSupercellProbe(const SupercellProbeClass &c) {
    SupercellProbeFit f;
    if (c.n < 3)
        return f;
    const double n = static_cast<double>(c.n);
    const double mp = c.sum_p / n, mi = c.sum_i / n;
    const double spp = c.sum_pp - n * mp * mp, spi = c.sum_pi - n * mp * mi, sii = c.sum_ii - n * mi * mi;
    f.mean_i = mi;
    f.mean_p = mp;
    f.mean_i_over_sigma = c.sum_i_over_sigma / n;
    if (spp > 0.0) {
        f.b = spi / spp;
        f.b_se = std::sqrt(std::max(0.0, sii - f.b * spi) / (n - 2.0) / spp);
    }
    f.a = mi - f.b * mp;
    return f;
}

void IndexAndRefine::ProbeSupercell(std::vector<int64_t> image_numbers) {
    std::sort(image_numbers.begin(), image_numbers.end());
    supercell_probe_frames_ = std::move(image_numbers);
    supercell_probe_by_frame_.clear();
}

SupercellProbe IndexAndRefine::GetSupercellProbe() {
    const std::unique_lock ul(supercell_probe_mutex_);
    SupercellProbe sum{};
    for (const auto &[image, f] : supercell_probe_by_frame_)
        for (int i = 0; i < 8; i++)
            for (int j = 0; j < 2; j++)
                sum[i][j] += f.probe[i][j];
    return sum;
}

std::optional<CrystalLattice> IndexAndRefine::GetSupercellProbePrimitive() {
    const std::unique_lock ul(supercell_probe_mutex_);
    if (supercell_probe_by_frame_.empty())
        return std::nullopt;
    return supercell_probe_by_frame_.rbegin()->second.primitive;
}

void IndexAndRefine::ProbeSupercellFrame(const DataMessage &msg, BraggPrediction &prediction,
                                         const BraggIntegrateFn &integrate, const IndexingOutcome &outcome,
                                         const BraggPredictionSettings &settings) {
    // The band the classes are read over. A superstructure class is weakest at low resolution (the two
    // halves of the cell differ in detail, not in position), so the band reaches to 3 A; 20 A keeps the
    // strongest, most overlap-prone low-order reflections of the lattice out of the denominator. The
    // prediction stops at 3 A as well, which is what keeps eight times the nodes of a frame affordable.
    constexpr float BAND_LOW_RES_A = 20.0f;
    constexpr float BAND_HIGH_RES_A = 3.0f;

    const CrystalLattice prim = outcome.lattice_candidate->ToPrimitive(outcome.symmetry.centering);
    const CrystalLattice super(prim.Vec0() * 2.0f, prim.Vec1() * 2.0f, prim.Vec2() * 2.0f);
    BraggPredictionSettings s = settings;
    s.centering = 'P';
    s.high_res_A = std::max(settings.high_res_A, BAND_HIGH_RES_A);
    ApplyPredictionRange(s, experiment, super);
    const auto nrefl = prediction.Calc(outcome.experiment, super, s);
    const std::vector<Reflection> integrated = integrate(prediction.GetReflections(), nrefl, msg.number);

    SupercellProbe frame{};
    for (const auto &r : integrated) {
        if (!(r.d > BAND_HIGH_RES_A && r.d <= BAND_LOW_RES_A) || !(r.sigma > 0.0f) || !std::isfinite(r.I)
            || !std::isfinite(r.partiality))
            continue;
        auto &c = frame[4 * (r.h & 1) + 2 * (r.k & 1) + (r.l & 1)][r.d > 5.0f ? 0 : 1];
        c.n++;
        c.sum_i += r.I;
        c.sum_i_over_sigma += r.I / r.sigma;
        c.sum_p += r.partiality;
        c.sum_pp += r.partiality * r.partiality;
        c.sum_pi += r.partiality * r.I;
        c.sum_ii += static_cast<double>(r.I) * r.I;
    }

    // The same supercell again, to the run's own limit (SupercellTrend). Its own prediction, so the band
    // above integrates exactly what it always has.
    BraggPredictionSettings s_trend = settings;
    s_trend.centering = 'P';
    ApplyPredictionRange(s_trend, experiment, super);
    const auto ntrend = prediction.Calc(outcome.experiment, super, s_trend);
    const std::vector<Reflection> &predicted = prediction.GetReflections();

    // The lattice's own reflections on this frame, binned on a grid of r3 squares so that every one
    // within r3 of a point is in the 3x3 squares around it.
    const float r3 = experiment.GetBraggIntegrationSettings().GetR3();
    const auto square = [r3](float x, float y) {
        return (static_cast<int64_t>(std::floor(x / r3)) << 32)
               | static_cast<uint32_t>(static_cast<int32_t>(std::floor(y / r3)));
    };
    std::unordered_map<int64_t, std::vector<std::pair<float, float>>> lattice_nodes;
    for (int i = 0; i < ntrend; i++)
        if (!((predicted[i].h | predicted[i].k | predicted[i].l) & 1))
            lattice_nodes[square(predicted[i].predicted_x, predicted[i].predicted_y)].emplace_back(
                    predicted[i].predicted_x, predicted[i].predicted_y);
    const auto clear_of_lattice = [&](float x, float y) {
        for (int dx = -1; dx <= 1; dx++)
            for (int dy = -1; dy <= 1; dy++) {
                const auto it = lattice_nodes.find(square(x + dx * r3, y + dy * r3));
                if (it == lattice_nodes.end())
                    continue;
                for (const auto &[nx, ny] : it->second)
                    if ((nx - x) * (nx - x) + (ny - y) * (ny - y) < r3 * r3)
                        return false;
            }
        return true;
    };

    SupercellTrend trend{};
    for (const auto &r : integrate(predicted, ntrend, msg.number)) {
        if (!(r.d <= SUPERCELL_TREND_D_A[0]) || !(r.sigma > 0.0f) || !std::isfinite(r.I))
            continue;
        const int c = 4 * (r.h & 1) + 2 * (r.k & 1) + (r.l & 1);
        if (c != 0 && !clear_of_lattice(r.predicted_x, r.predicted_y))
            continue;
        int sh = 0;
        while (r.d <= SUPERCELL_TREND_D_A[sh + 1])
            sh++;
        auto &t = trend[c][sh];
        t.n++;
        t.sum_i += r.I;
        t.sum_i_over_sigma += r.I / r.sigma;
        t.sum_ii += static_cast<double>(r.I) * r.I;
        if (std::isfinite(r.partiality)) {
            t.sum_p += r.partiality;
            t.sum_pp += r.partiality * r.partiality;
            t.sum_pi += r.partiality * r.I;
        }
    }

    prediction.ReleaseCapacity();

    const std::unique_lock ul(supercell_probe_mutex_);
    supercell_probe_by_frame_.insert_or_assign(msg.number, ProbedFrame{frame, trend, prim});
}

std::optional<RefinementPrior> IndexAndRefine::EstimateRefinementPrior() {
    const std::unique_lock ul(frame_refinement_mutex_);
    std::vector<int64_t> frames;
    std::vector<FrameRefinement> track;
    for (const auto &[f, r]: frame_refinement_) {
        frames.push_back(f);
        track.push_back(r);
    }
    if (track.size() < 2 * REFINEMENT_NEIGHBOURS + 1)
        return std::nullopt;
    const auto median = [](std::vector<float> &v) {
        std::ranges::nth_element(v, v.begin() + v.size() / 2);
        return v[v.size() / 2];
    };
    // The track's smooth part: each component's median over the frames within REFINEMENT_NEIGHBOURS
    // images, the frame itself included. A crystal that moves moves it; a frame whose fit jumped on its
    // own does not. Its mean square about the sweep is the width the crystal's real motion has.
    double sum_w = 0.0, sum_b = 0.0;
    std::vector<float> c[5];
    for (size_t i = 0; i < track.size(); i++) {
        for (auto &v: c)
            v.clear();
        for (size_t j = i > REFINEMENT_NEIGHBOURS ? i - REFINEMENT_NEIGHBOURS : 0;
             j < track.size() && frames[j] <= frames[i] + REFINEMENT_NEIGHBOURS; j++) {
            if (frames[j] < frames[i] - REFINEMENT_NEIGHBOURS)
                continue;
            c[0].push_back(track[j].rotation.x);
            c[1].push_back(track[j].rotation.y);
            c[2].push_back(track[j].rotation.z);
            c[3].push_back(track[j].beam_dx);
            c[4].push_back(track[j].beam_dy);
        }
        for (int k = 0; k < 3; k++)
            sum_w += std::pow(median(c[k]), 2);
        for (int k = 3; k < 5; k++)
            sum_b += std::pow(median(c[k]), 2);
    }
    const double n = static_cast<double>(track.size());
    return RefinementPrior{.orientation_rad = std::max(std::sqrt(sum_w / (3.0 * n)), MIN_PRIOR_ORIENTATION_RAD),
                           .beam_px = std::max(std::sqrt(sum_b / (2.0 * n)), MIN_PRIOR_BEAM_PX)};
}

SupercellTrend IndexAndRefine::GetSupercellTrend() {
    const std::unique_lock ul(supercell_probe_mutex_);
    SupercellTrend sum{};
    for (const auto &[image, f] : supercell_probe_by_frame_)
        for (int i = 0; i < 8; i++)
            for (int j = 0; j < SUPERCELL_TREND_SHELLS; j++)
                sum[i][j] += f.trend[i][j];
    return sum;
}

std::optional<IndexAndRefine::IndexingOutcome>
IndexAndRefine::DetermineRefineAnalyze(DataMessage &msg, const SpotFindingSettings &spot_finding_settings,
                                      bool integrating, int64_t *spots_on_lattice,
                                      FrameIndexerCalls *frame_calls, float spindle_offset_deg) {
    if (!indexer_ || !spot_finding_settings.indexing)
        return std::nullopt;

    IndexingOutcome outcome(experiment);

    if (rotation_indexer)
        outcome = DetermineLatticeAndSymmetryRotation(msg, spindle_offset_deg);
    else
        outcome = DetermineLatticeAndSymmetry(msg, frame_calls);

    if (!outcome.lattice_candidate)
        return std::nullopt;

    if (experiment.GetIndexingSettings().GetGeomRefinementAlgorithm() != GeomRefinementAlgorithmEnum::None)
        RefineGeometryIfNeeded(msg, outcome, integrating);

    if (!outcome.lattice_candidate.has_value())
        return std::nullopt;

    // AnalyzeIndexing answers "is this frame worth integrating"; msg.indexing_result carries the
    // stricter "does this frame index on its own", which on rotation is not the same question.
    if (!AnalyzeIndexing(msg, outcome.experiment, *outcome.lattice_candidate, outcome.extra_lattice_candidates,
                         spots_on_lattice, integrate_every_frame_))
        return std::nullopt;

    FrameSpotIndices spots;
    spots.hkl = decltype(spots.hkl)(decltype(spots.hkl)::allocator_type(&reflection_arena));
    if (!rotation_indexer) {
        const bool index_ice_rings = experiment.GetIndexingSettings().GetIndexIceRings();
        const auto on_lattice = [](const SpotToSave &sp) { return sp.indexed && sp.lattice == 0; };
        spots.hkl.reserve(std::count_if(msg.spots.begin(), msg.spots.end(), [&](const SpotToSave &sp) {   // kept to the run's end
            return (index_ice_rings || !sp.ice_ring) && on_lattice(sp);
        }));
        for (const auto &sp : msg.spots) {
            if (!index_ice_rings && sp.ice_ring)
                continue;
            if (on_lattice(sp))
                spots.hkl.push_back({static_cast<int16_t>(sp.h), static_cast<int16_t>(sp.k), static_cast<int16_t>(sp.l)});
            else
                spots.off_lattice++;
        }
    }
    {
        std::unique_lock ul(reflections_mutex);
        frame_indexed[msg.number] = FrameIndexed{outcome.lattice_candidate->GetUnitCell(), std::move(spots)};
    }
    msg.lattice_type = outcome.symmetry;
    if (frame_calls && !frame_calls->lattice_found)
        frame_calls->lattice_found = frame_calls->searched;
    return outcome;
}

void IndexAndRefine::ProcessImage(DataMessage &msg,
                                  const SpotFindingSettings &spot_finding_settings,
                                  BraggPrediction &prediction,
                                  const BraggIntegrateFn &integrate,
                                  const BraggIntegrateFn &probe_integrate,
                                  FrameIndexerCalls *frame_calls) {
    auto outcome = DetermineRefineAnalyze(msg, spot_finding_settings, true, nullptr, frame_calls);
    if (outcome && spot_finding_settings.quick_integration)
        QuickPredictAndIntegrate(msg, spot_finding_settings, prediction, integrate, *outcome, probe_integrate);
}

bool IndexAndRefine::IndexFrameOnly(DataMessage &msg, const SpotFindingSettings &spot_finding_settings,
                                    FrameIndexerCalls *frame_calls) {
    // The per-frame verdict, not "was there anything to integrate": this is what the rotation first pass
    // scores candidate lattices on, and on rotation a frame can be integrable without indexing on its
    // own (AnalyzeIndexing), which would score a sparse frame for every candidate alike.
    return DetermineRefineAnalyze(msg, spot_finding_settings, false, nullptr, frame_calls).has_value()
           && msg.indexing_result.value_or(false);
}

int64_t IndexAndRefine::CountSpotsOnLattice(DataMessage &msg, const SpotFindingSettings &spot_finding_settings,
                                            float spindle_offset_deg) {
    int64_t spots_on_lattice = 0;
    DetermineRefineAnalyze(msg, spot_finding_settings, false, &spots_on_lattice, nullptr, spindle_offset_deg);
    return spots_on_lattice;
}

std::optional<RotationIndexerResult> IndexAndRefine::FinalizeRotationIndexing() {
    if (rotation_indexer)
        return rotation_indexer->GetLattice();
    return {};
}

std::optional<RotationIndexer::ConstrainedRefit>
IndexAndRefine::RefineRotationLatticeConstrained(const CrystalLattice &latt,
                                                 gemmi::CrystalSystem system) const {
    if (!rotation_indexer)
        return {};
    return rotation_indexer->RefineConstrained(latt, system);
}

IndexAndRefine &IndexAndRefine::ReferenceIntensities(std::vector<MergedReflection> &reference) {
    // An external reference is trusted to be in the correct hand, so use it to break the merohedral
    // indexing ambiguity per image (serial stills index each crystal independently).
    reindex_resolver = std::make_unique<ReindexAmbiguityResolver>(experiment, reference);
    return *this;
}

void IndexAndRefine::ScaleImage(DataMessage &msg, std::span<Reflection> reflections, CrystalLattice &latt) {
    if (!reindex_resolver)
        return;

    // The external reference fixes the cell/space group, breaks the indexing ambiguity and reports CCref,
    // but is NEVER a scale anchor: scaling an image against a foreign dataset injects cross-dataset
    // systematics and is a worse reference than the data's own merge, so scaling self-references at the
    // post-measurement merge for both workflows. Rotation resolves the ambiguity globally and self-scales
    // in RotationScaleMerge (ChooseReindex / ReferenceIntensityCC), so there is nothing to do per image.
    // Stills resolve the merohedral ambiguity per image here (each crystal indexes in a random hand; pick
    // the hand best-correlated with the reference, once and for good).
    if (experiment.IsRotationIndexing())
        return;

    auto scaling_start_time = std::chrono::steady_clock::now();
    reindex_resolver->Resolve(reflections, latt);
    auto scaling_end_time = std::chrono::steady_clock::now();
    msg.image_scale_time_s = std::chrono::duration<float>(scaling_end_time - scaling_start_time).count();
}

ScalingResult IndexAndRefine::ScaleAllImages(const std::vector<MergedReflection> &reference, size_t nthreads) {
    ScaleOnTheFly scaling(experiment, reference);
    scaling.Scale(integration_outcome, nthreads);
    return ScalingResult(integration_outcome);
}

std::optional<UnitCell> IndexAndRefine::GetConsensusUnitCell(SubLatticeTest *sub_lattice) const {
    const auto dist_tolerance = experiment.GetIndexingSettings().GetUnitCellDistTolerance();
    const auto angle_tolerance = experiment.GetIndexingSettings().GetUnitCellAngleTolerance_deg();

    if (rotation_indexer) {
        auto result = rotation_indexer->GetLattice();
        if (!result)
            return {};
        return result->lattice.GetUnitCell();
    }

    // The cell of the frames that are merged: where the per-image outcomes are kept, a frame the merge
    // has left out (its reflections cleared, e.g. by the given-cell population filter) does not count.
    std::vector<UnitCell> cells;
    std::vector<const FrameSpotIndices *> spots;
    {
        std::unique_lock ul(reflections_mutex);
        cells.reserve(frame_indexed.size());
        for (const auto &[i, f] : frame_indexed) {
            if (retain_outcomes_ && !outcome_taken[i] && integration_outcome[i].Empty())
                continue;
            if (f.cell.is_finite()) {
                cells.emplace_back(f.cell);
                spots.push_back(&f.spots);
            }
        }
    }

    if (cells.empty())
        return {};

    if (experiment.GetUnitCell()) {
        std::vector<UnitCell> accepted;
        accepted.reserve(cells.size());

        // A frame whose lattice is the given cell in another setting (axes in another order, another
        // monoclinic or centred choice) counts on the given cell's axes - the merge puts it there
        // (RelabelOnSublattice) - rather than being left out. Compared axis by axis only, a run whose
        // frames all index in another setting than the one typed after -C has no consensus at all.
        for (const auto &cell: cells) {
            if (cell.is_close(*experiment.GetUnitCell(), dist_tolerance, angle_tolerance))
                accepted.emplace_back(cell);
            else if (const auto on_ref = CellOnReference(cell, *experiment.GetUnitCell(),
                                                         experiment.GetIndexingSettings()))
                accepted.emplace_back(*on_ref);
        }

        return MeanUnitCell(accepted);
    }

    // The frames on the cell the most frames are close to. Every frame's cell is a candidate up to
    // VOTE_CANDIDATES frames; past that, VOTE_CANDIDATES of them spread evenly over the run, each counted
    // against every frame: a vote of every frame against every frame grows as the square of the run, which at
    // millions of frames never ends, and the cell a run's frames crowd around is among tens of thousands of them.
    constexpr size_t VOTE_CANDIDATES = 65536;
    const auto vote = [&] {
        const size_t n_candidates = std::min(cells.size(), VOTE_CANDIDATES);
        std::vector<size_t> count(n_candidates, 0);
        ParallelFor(static_cast<int>(n_candidates), AvailableCpus(), [&](int c) {
            const UnitCell &ref = cells[c * cells.size() / n_candidates];
            for (const auto &cell: cells)
                count[c] += cell.is_close(ref, dist_tolerance, angle_tolerance);
        });
        size_t best_count = 0;
        UnitCell best_reference{};
        for (size_t c = 0; c < n_candidates; ++c)
            if (count[c] > best_count) {
                best_count = count[c];
                best_reference = cells[c * cells.size() / n_candidates];
            }
        std::vector<size_t> accepted;
        for (size_t i = 0; i < cells.size() && best_count > 0; i++) {
            if (cells[i].is_close(best_reference, dist_tolerance, angle_tolerance))
                accepted.push_back(i);
        }
        return accepted;
    };

    std::vector<size_t> accepted = vote();
    if (accepted.empty())
        return {};

    // The cell the frames voted for can be a supercell of the crystal's, its extra nodes empty: then each of
    // those frames counts with its cell's sub-lattice, and the vote is taken again - with the frames indexed
    // on the crystal's cell as they are. The merge puts the supercell frames on it (RelabelOnSublattice).
    std::vector<const FrameSpotIndices *> accepted_spots;
    for (const size_t i: accepted)
        accepted_spots.push_back(spots[i]);
    const SubLatticeTest test = TestSubLattices(accepted_spots, experiment.GetIndexingSettings().GetTolerance(),
                                                AvailableCpus());
    if (sub_lattice)
        *sub_lattice = test;
    if (test.adopt) {
        for (const size_t i: accepted)
            cells[i] = SubLatticeCell(cells[i], test.translation, test.index);
        accepted = vote();
    }

    std::vector<UnitCell> on_consensus;
    for (const size_t i: accepted)
        on_consensus.push_back(cells[i]);
    return MeanUnitCell(on_consensus);
}

size_t IndexAndRefine::FrameSpotCount(int64_t image) const {
    std::unique_lock ul(reflections_mutex);
    const auto it = frame_indexed.find(image);
    return it == frame_indexed.end() ? 0 : it->second.spots.hkl.size();
}

void IndexAndRefine::ForgetFrame(int64_t image) {
    std::unique_lock ul(reflections_mutex);
    integration_outcome.at(image) = IntegrationOutcome{};
    if (const auto it = frame_indexed.find(image); it != frame_indexed.end())
        it->second.spots = FrameSpotIndices{};
}

IntegrationOutcome IndexAndRefine::TakeIntegrationOutcome(int64_t image) {
    const std::unique_lock ul(reflections_mutex);
    outcome_taken.at(image) = 1;
    return std::move(integration_outcome.at(image));
}

std::vector<IntegrationOutcome> &IndexAndRefine::GetIntegrationOutcome() {
    return integration_outcome;
}

const std::vector<IntegrationOutcome> &IndexAndRefine::GetIntegrationOutcome() const {
    return integration_outcome;
}

void IndexAndRefine::ForceRotationIndexerLattice(const CrystalLattice &lattice) {
    if (rotation_indexer)
        rotation_indexer->ForceLattice(lattice);
}

void IndexAndRefine::ForceRotationIndexerResult(const RotationIndexerResult &result) {
    if (rotation_indexer)
        rotation_indexer->ForceResult(result);
}
