// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include "../../common/CUDAWrapper.h"
#include "../../common/ParallelFor.h"
#include "RotationScaleMerge.h"
#include "RotationScaleMergeGPU.h"   // SurfaceTerm, the surface fit's term on both paths
#include "CorrectionSurfaceSums.h"

#include <algorithm>
#include <bit>
#include <atomic>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <sstream>
#include <future>
#include <limits>
#include <numeric>
#include <random>
#include <unordered_map>

#if defined(_MSC_VER) && (defined(_M_X64) || defined(_M_IX86))
#include <xmmintrin.h>
#endif

#include <gemmi/unitcell.hpp>
#include <gemmi/symmetry.hpp>

#include "AndersonMixing.h"
#include "Jackknife.h"
#include "HKLKey.h"
#include "RfreeFlags.h"
#include "FrenchWilson.h"
#include "ResolutionCutoff.h"
#include "WilsonOutliers.h"
#include "WilsonOutliersGPU.h"
#include "PairSortGPU.h"
#include "ErrorModelGPU.h"
#include "OutlierBand.h"
#include "../../common/CorrelationCoefficient.h"
#include "../../common/CrystalLattice.h"
#include "../../common/Definitions.h"
#include "../../common/JFJochException.h"
#include "../../common/JFJochMath.h"
#include "../../common/ResolutionShells.h"

namespace {
    // These mirror the per-image ScaleOnTheFly / Merge rocking-curve physics verbatim so this flat
    // implementation is numerically identical - see the comments there for the details.
    constexpr size_t MIN_REFLECTIONS = 20;                 // per-frame scale needs at least this many
    // Per-frame scaling of the PARTIALS needs a frame to carry many rocking events: within one rocking
    // curve a change of scale and an error of the partiality model are the same thing, and only events
    // caught at different points of their curves tell them apart. On a fine-sliced sparse sweep the fit
    // takes one for the other - G swung 0.23..1.2 with a 180 deg period on a small-molecule sweep whose
    // own frame scale varies 0.79..0.99 (XDS), and the merge carried an hkl-dependent bias that the
    // equivalents cannot see but a refinement against the known structure does (R1 0.096 -> 0.062
    // without it). Below this the per-frame scale comes from the fulls alone, as XDS takes it. This is
    // the PRIOR: Run merges both ways and overrides it where its merge has no resolved error model and
    // the other has (PartialScalingWins).
    constexpr double MIN_EVENTS_PER_FRAME_SCALE_PARTIALS = 50.0;
    constexpr int64_t MIN_REFLECTIONS_FOR_IMAGE_CC = 20;   // below this a frame's CC means nothing
    // The per-frame scaling loop has settled when the scales moved less than this between two
    // iterations, as the rms of |log(G_new/G_old)| over the frames fitted in both. Tight enough that the
    // merge no longer depends on where a loop stopped: with Anderson mixing a loop gets here in fewer
    // rounds than a plain one took to 1e-3.
    constexpr double SCALING_TOLERANCE = 1e-5;
    // The correction surfaces (ApplyCellSurface) are NOT run to that tolerance: their fit stops once a
    // round moves the cell factors by less than this, as the rms of |log| of the update. Their fixed
    // point is worse than where this stops them: run to 1e-5 (up to 300 rounds), the detector-frame
    // surfaces walked along the resolution direction the gauge projects out - 1.2x -> 8.5x of ramp
    // removed on one set, 15 -> 283 rounds - their held-out half-set gain fell (+0.026 -> -0.031 per
    // shell on one small-molecule set, -0.28 -> -0.78 on a protein), and ISa fell 37 -> 18, 22.8 -> 19.6,
    // 7.4 -> 5.3, 17.0 -> 15.3 and 31.0 -> 18.1 on five of 23 sets, with SHELXL R1 0.0307 -> 0.0328 on
    // one. The prior and the gates the surfaces carry were calibrated at this tolerance.
    constexpr double SURFACE_TOLERANCE = 1e-3;
    // The rounds of history the per-frame scaling loops are accelerated with (AndersonMixing). Their slow
    // directions are a few smooth modes over the sweep: measured on a 4nwv-class sweep, 3, 5 and 8 rounds
    // take its ten loops in 92, 91 and 90 iterations, against 364 without.
    constexpr int SCALING_ANDERSON_DEPTH = 5;
    // The loops are accelerated only once their step is below this: Anderson mixing models the map near
    // its fixed point, and a loop still further out is as likely to be walking.
    constexpr double SCALING_ANDERSON_ONSET = 1e-2;
    // A scaling loop has stopped settling when the trend of log(step) over its last this many rounds is
    // not falling (StepsStoppedFalling): a steady slow fall is a loop still contracting, a flat or
    // rising trend is not.
    constexpr int SCALING_STALL_WINDOW = 6;
    // The per-frame scale is smoothed over at least this many rocking curves (see Run).
    constexpr int SMOOTH_G_MIN_ROCKING_EVENTS = 6;

    // ShrinkToRestrained reads two variances off the frames of the sweep; on fewer frames than this
    // neither of them means anything, and the restraint is kept whole.
    constexpr size_t MIN_FRAMES_FOR_SHRINKAGE = 20;
    // Interleaved folds of the cross-validation that sets the smoothness of the fulls' scale.
    constexpr int CV_FOLDS = 5;

    // A fitted per-frame scale below this fraction of the run's typical frame (of the median, for the
    // fulls - see DropCollapsedScales) is not a measurement of anything: it would mean the frame received
    // 2% of its neighbours' dose while still producing indexable spots.
    // It matters because the scale enters as 1/G, so a G that collapses toward zero multiplies every
    // intensity on that frame without bound - and sigma by the identical factor, which is why no
    // sigma-based outlier test can see it. Measured over 12 rotation crystals in the default
    // configuration, the smallest LEGITIMATE min(G)/median(G) is 0.070; the case this bound exists for
    // sat at 0.0017 (a 546x amplification that put 99% of sum(I^2) into 0.66% of the observations and
    // took the merged CC1/2 from 93.7% to 17.2%). 0.02 is 3.5x below anything real and 12x above the
    // failure. Against the typical frame, over the 252 merged sets of one battery (read off their final
    // per-frame scales), the smallest merged frame of a set that drops none sat at 0.036.
    constexpr double MIN_CREDIBLE_SCALE_RATIO = 0.02;

    // The same quantity, for the P1 merge that feeds the de-novo space-group search only. That merge
    // needs a much tighter floor than the production one, because what protects the production merge
    // from a badly-scaled frame is multiplicity: in the determined symmetry a reflection is measured
    // ten or twenty times and --reject-outliers throws the amplified observation out, while the search
    // merges in P1, where a reflection has two or three observations and no majority exists to call any
    // of them an outlier. The frame's own scale error is not in its sigma either (see above), so the
    // bad value lands in the merged intensity at full weight. It is the operator correlations that pay:
    // on a crystal that repeatedly left the beam over a full turn, 15% of frames scaled below a tenth
    // of the run median and every 422 operator read 0.08-0.38 on a merge whose own data give CC1/2 96%
    // and R_meas 21-30% in that very point group once it is assumed.
    //
    // A tenth, because that is where the two populations sit. Over the 39-crystal rotation battery, 33
    // crystals have NOT ONE frame below a tenth of their median scale, so the filter is inert on them
    // by construction; of the six that do, five spend 0.1-3.5% of their frames there and the crystal
    // above spends 15%. Its next stop down, a twentieth, leaves that crystal's operators at 0.13-0.41 -
    // still under the gate - and a fifth buys another 0.09 of correlation for frames the battery says
    // are real (the smallest legitimate min(G)/median(G) measured is 0.070). This is a filter of the
    // search pass alone: like the |zeta| filter beside it, it is undone before the production merge,
    // which keeps every frame.
    constexpr double SEARCH_MIN_SCALE_RATIO = 0.1;

    // Rotation width per batch of the radiation-damage curve - and of the delta-CC1/2 ledger, which
    // deliberately reuses it rather than choosing a granularity of its own. In degrees rather than
    // images so that re-slicing the same experiment does not change the unit.
    constexpr double MONITOR_BATCH_DEG = 10.0;

    // --- Sweep-quality diagnostic (MeasureSweepQuality) ---
    // A stretch is reported only when BOTH per-frame channels are down: the scale (how much the crystal
    // diffracted) and the CC to merge (whether what it diffracted is still usable). The CC channel is what
    // keeps a merely attenuated stretch out - absorption and flux scale a frame's intensities without
    // changing how well they correlate with the merged reference, and a strong crystal seen through a 4x
    // absorption dip is still good data.
    constexpr int    SWEEP_MIN_SCALED_FRAMES = 20;  // fewer than this and the run gauges mean nothing
    constexpr double SWEEP_WINDOW_DEG = 5.0;        // running-median window for both channels
    constexpr double SWEEP_MIN_RANGE_DEG = 5.0;     // shorter than this is a fluctuation, not a stretch
    constexpr double SWEEP_SCALE_FRACTION = 0.5;    // scale below this fraction of the run median
    constexpr double SWEEP_CC_FRACTION = 0.7;       // ... and CC below this fraction of the run median
    constexpr double SWEEP_DEAD_FRACTION = 0.25;    // scaled frames below this: nothing was recorded
    constexpr double SWEEP_LOST_FRACTION = 0.8;     // scaled frames below this x the run's: frames lost
    constexpr double SWEEP_DECAY_CC_FRACTION = 0.7; // CC already this far down before a terminal range
    constexpr double SWEEP_FULL_TURN_DEG = 350.0;   // a once-per-revolution claim needs a whole revolution
    constexpr double SWEEP_HARMONIC_R2 = 0.7;       // the fundamental must explain this much of log-scale
    constexpr double SWEEP_HARMONIC_RATIO = 1.5;    // ... and dominate the 180 deg (crystal-shape) term
    constexpr double SWEEP_HARMONIC_DEPTH = 1.5;    // ... at this peak-to-trough of the FITTED fundamental
                                                    //     (the observed curve swings further; the gate that
                                                    //     guarantees the modulation costs data is the CC dip)
    constexpr double SWEEP_HARMONIC_CC_DIP = 0.8;   // ... and cost real signal at its trough

    constexpr double CHI2_1_MEDIAN = 0.454936;
    // A post-scale-fulls correction surface (decay / absorption) is applied only if its held-out
    // cross-validation improvement exceeds this fraction of the held-out scatter. A margin (not just >0)
    // stops it acting on marginal, noise-level "improvements" that leave the merged quality unchanged or
    // slightly worse - a correction should engage only when the generalizing signal is clear.
    constexpr double CV_MIN_RELATIVE_GAIN = 0.02;

    double SafeInv(double x, double fallback) {
        if (!std::isfinite(x) || x == 0.0)
            return fallback;
        return 1.0 / x;
    }

    // Kabsch rotation partiality: the fraction of a reflection recorded in the sampled slice, from the
    // erf of the rocking angle relative to the mosaic width. Identical to ScaleOnTheFly's RotationPartiality
    // (and the predictor's), so recomputing here just swaps in the smoothed mosaicity.
    float RotationPartiality(double delta_phi_deg, double zeta, double mosaicity_deg, double wedge_deg) {
        const double half_wedge = wedge_deg / 2.0;
        const double c1 = zeta / std::sqrt(2.0);
        const double arg_plus = (delta_phi_deg + half_wedge) * c1 / mosaicity_deg;
        const double arg_minus = (delta_phi_deg - half_wedge) * c1 / mosaicity_deg;
        return static_cast<float>((std::erf(arg_plus) - std::erf(arg_minus)) / 2.0);
    }

    // A key that names an observation by what it IS - the raw Miller index it was predicted at and the
    // frame its rocking curve peaked on - rather than by where it happens to sit in an array. Those two
    // are integers carried through every path unchanged, so the key cannot drift between builds.
    uint64_t ObservationKey(int32_t h, int32_t k, int32_t l, int32_t frame) {
        uint64_t z = static_cast<uint64_t>(static_cast<uint32_t>(h)) * 0x9E3779B97F4A7C15ULL
                   ^ static_cast<uint64_t>(static_cast<uint32_t>(k)) * 0xC2B2AE3D27D4EB4FULL
                   ^ static_cast<uint64_t>(static_cast<uint32_t>(l)) * 0x165667B19E3779F9ULL
                   ^ static_cast<uint64_t>(static_cast<uint32_t>(frame)) * 0x27D4EB2F165667C5ULL;
        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
        return z ^ (z >> 31);
    }

    // Split each cell's observations into two half-sets of equal size, for CC1/2 and CCanom: an
    // observation's half is the PARITY OF ITS RANK among the cell's members ordered by ObservationKey.
    //
    // Following Karplus & Diederichs (2012) Science 336, 1030-1033.
    //
    // Two properties follow, and both are the point. It is exactly balanced - floor(n/2) against
    // ceil(n/2), as in XDS, and agreeing with cctbx (iotbx.merging_statistics) - so no reflection ends
    // up with an empty half and silently drops out of the statistic. And a rank is a property of the
    // SET, not of the order the set is walked in, so the device path (which holds the fulls in emit
    // order) and the host path (frame order) assign the same halves and report the same CC1/2 bit for
    // bit.
    //
    // Ranked by sorting the cell's keys, not by comparing every pair: a cell's size is a reflection's
    // multiplicity - tens normally, but hundreds to thousands on a sweep whose geometry put every
    // reflection on every frame, where a pair loop cost tens of seconds a merge.
    // Equal keys (a 64-bit collision) share a rank, which costs one unit of balance and is still
    // order-independent. One cell at a time, with its members in hand - in any order, the rank being a
    // property of the set - so a caller holding the cells' members (a group CSR) hands them over cell by
    // cell on all threads.
    void AssignHalvesOfMembers(const std::vector<uint64_t> &key, const int32_t *member, int m,
                               std::vector<uint8_t> &half) {
        thread_local std::vector<uint64_t> sorted;
        sorted.resize(m);
        for (int a = 0; a < m; ++a)
            sorted[a] = key[member[a]];
        std::sort(sorted.begin(), sorted.end());
        for (int a = 0; a < m; ++a) {
            const auto rank = std::lower_bound(sorted.begin(), sorted.end(), key[member[a]]) - sorted.begin();
            half[member[a]] = static_cast<uint8_t>(rank & 1);
        }
    }

    // The same split with a GROUP of observations as the unit dealt, not one: members with equal keys
    // (here key[a] belongs to member[a]) share a half, and the distinct keys alternate in their order -
    // the parity of a key's rank among the distinct keys.
    void AssignHalvesOfGroups(const std::vector<uint64_t> &key, const int32_t *member, int m,
                              std::vector<uint8_t> &half) {
        std::vector<uint64_t> distinct(key.begin(), key.begin() + m);
        std::sort(distinct.begin(), distinct.end());
        distinct.erase(std::unique(distinct.begin(), distinct.end()), distinct.end());
        for (int a = 0; a < m; ++a) {
            const auto rank = std::lower_bound(distinct.begin(), distinct.end(), key[a]) - distinct.begin();
            half[member[a]] = static_cast<uint8_t>(rank & 1);
        }
    }

    // Number the distinct keys in the order they first appear - what interning key[0], key[1], ... into
    // a map in that order hands out - by a sort instead of a map: a key's number is how many distinct
    // keys first appear before it. On a P1 merge there are millions of keys, and a hash map takes them
    // one at a time on one thread.
    std::vector<int32_t> NumberByFirstAppearance(const std::vector<uint64_t> &key, size_t nthreads,
                                                 int &n_distinct) {
        const int n = static_cast<int>(key.size());
        struct KeyAt { uint64_t key; int32_t at; };
        std::vector<KeyAt> sorted(n);
        ParallelChunks(n, ThreadsForWork(key.size(), nthreads), [&](int lo, int hi) {
            for (int i = lo; i < hi; ++i) sorted[i] = {key[i], i};
        });
        ParallelSort(sorted.begin(), sorted.end(), nthreads, [](const KeyAt &a, const KeyAt &b) {
            return a.key < b.key || (a.key == b.key && a.at < b.at);
        });
        // leader[i]: the first position holding key[i]; first[i]: i is that position.
        std::vector<int32_t> leader(n);
        std::vector<uint8_t> first(n, 0);
        for (int j = 0, lead = 0; j < n; ++j) {
            if (j == 0 || sorted[j].key != sorted[j - 1].key) {
                lead = sorted[j].at;
                first[lead] = 1;
            }
            leader[sorted[j].at] = lead;
        }
        std::vector<int32_t> number(n);
        n_distinct = 0;
        for (int i = 0; i < n; ++i)
            if (first[i]) number[i] = n_distinct++;
        for (int i = 0; i < n; ++i)
            number[i] = number[leader[i]];
        return number;
    }

    // The i in [0, n) with keep(i), in ascending order, found on all threads: fixed blocks count their
    // own, a prefix places them, and every block writes its own stretch - the list the serial walk
    // would have pushed back, whatever the thread count.
    template <class Keep>
    std::vector<int32_t> KeptIndices(int n, size_t nthreads, Keep keep) {
        const int nb = ReductionBlocks(n, 16384);
        const auto begin = [&](int b) { return static_cast<int>(static_cast<int64_t>(n) * b / nb); };
        std::vector<int32_t> at(nb + 1, 0);
        ParallelFor(nb, nthreads, [&](int b) {
            int c = 0;
            for (int i = begin(b); i < begin(b + 1); ++i) c += keep(i) ? 1 : 0;
            at[b + 1] = c;
        });
        for (int b = 0; b < nb; ++b) at[b + 1] += at[b];
        std::vector<int32_t> out(nb > 0 ? at[nb] : 0);
        ParallelFor(nb, nthreads, [&](int b) {
            int k = at[b];
            for (int i = begin(b); i < begin(b + 1); ++i)
                if (keep(i)) out[k++] = i;
        });
        return out;
    }

    // The values a sort of v (finite) would put at each of `rank`, without sorting it: a float orders
    // as its bit pattern does once the negative ones are turned round and put below the others, so one
    // pass counts the values under each pattern's top 16 bits, and a second collects the few bins the
    // ranks fall in, to select among. An order statistic is a value, the same however it is found.
    std::vector<float> OrderStatistics(const std::vector<float> &v, const std::vector<size_t> &rank,
                                       size_t nthreads) {
        constexpr int NBIN = 1 << 16;
        auto bin = [](float x) {
            const uint32_t u = std::bit_cast<uint32_t>(x);
            return static_cast<int>(((u >> 31) ? ~u : u | 0x80000000u) >> 16);
        };
        const size_t n = v.size();
        const int nch = static_cast<int>(ThreadsForWork(n, nthreads));
        auto cpart = [n, nch](int c) { return n * static_cast<size_t>(c) / static_cast<size_t>(nch); };
        std::vector<std::vector<int64_t>> count(nch, std::vector<int64_t>(NBIN, 0));
        ParallelChunks(nch, nthreads, [&](int clo, int chi) {
            for (int c = clo; c < chi; ++c)
                for (size_t i = cpart(c); i < cpart(c + 1); ++i)
                    ++count[c][bin(v[i])];
        });
        std::vector<int64_t> below(NBIN + 1, 0);   // how many values sit in the bins under each one
        for (int b = 0; b < NBIN; ++b) {
            below[b + 1] = below[b];
            for (int c = 0; c < nch; ++c) below[b + 1] += count[c][b];
        }
        std::vector<int> rank_bin(rank.size()), slot(NBIN, -1);
        int n_slot = 0;
        for (size_t r = 0; r < rank.size(); ++r) {
            rank_bin[r] = static_cast<int>(std::upper_bound(below.begin(), below.end(),
                                                            static_cast<int64_t>(rank[r])) - below.begin()) - 1;
            if (slot[rank_bin[r]] < 0) slot[rank_bin[r]] = n_slot++;
        }
        std::vector<std::vector<std::vector<float>>> part(nch, std::vector<std::vector<float>>(n_slot));
        ParallelChunks(nch, nthreads, [&](int clo, int chi) {
            for (int c = clo; c < chi; ++c)
                for (size_t i = cpart(c); i < cpart(c + 1); ++i)
                    if (const int k = slot[bin(v[i])]; k >= 0) part[c][k].push_back(v[i]);
        });
        std::vector<float> out(rank.size());
        for (size_t r = 0; r < rank.size(); ++r) {
            const int k = slot[rank_bin[r]];
            std::vector<float> in_bin;
            for (const auto &p : part) in_bin.insert(in_bin.end(), p[k].begin(), p[k].end());
            const auto nth = in_bin.begin() + (static_cast<int64_t>(rank[r]) - below[rank_bin[r]]);
            std::nth_element(in_bin.begin(), nth, in_bin.end());
            out[r] = *nth;
        }
        return out;
    }

    // A sum over [0, n) formed on all threads, in a split that depends on n alone: add(part, i) folds
    // element i into its block's partial, and the partials are merged in block order (ParallelBlocks), so
    // the sum has the same bits at every thread count - though not those of the one serial walk.
    template <class S, class Add, class Merge>
    S FixedBlockSum(int n, size_t nthreads, const S &zero, Add add, Merge merge) {
        std::vector<S> part(ReductionBlocks(n), zero);
        ParallelBlocks(n, nthreads, [&](int b, int lo, int hi) {
            for (int i = lo; i < hi; ++i) add(part[b], i);
        });
        S total = zero;
        for (const S &p : part) merge(total, p);
        return total;
    }
    // Element-wise sum of equal-length arrays, the merge FixedBlockSum takes for per-batch / per-shell sums.
    template <size_t K>
    void AddArrays(std::array<std::vector<double>, K> &to, const std::array<std::vector<double>, K> &from) {
        for (size_t k = 0; k < K; ++k)
            for (size_t j = 0; j < to[k].size(); ++j) to[k][j] += from[k][j];
    }

    // Ask for the cache line at p ahead of its use. Only a hint: it changes no result.
    inline void Prefetch(const void *p) {
#if defined(_MSC_VER) && (defined(_M_X64) || defined(_M_IX86))
        _mm_prefetch(static_cast<const char *>(p), _MM_HINT_T0);
#elif defined(__GNUC__) || defined(__clang__)
        __builtin_prefetch(p);
#endif
    }

    // Per-frame scale, linear in G: the weighted least-squares slope of the observations on their
    // reference, G = sum w^2 c I / sum w^2 c^2. PLAIN, not the Cauchy-reweighted fit ScaleOnTheFly
    // solves: iterated against a reference that is itself refitted every round, the robust weights
    // drift. A frame whose scale is off by a third has its strong reflections at ten-sigma residuals,
    // which the Cauchy loss all but drops, so the fit is then carried by the weak reflections and
    // moves away from the answer instead of towards it; measured on the partials of a 360 deg sweep,
    // the loop shrank every scale by 10-30% per round for thirty rounds under the robust fit and
    // settled in fourteen under the plain one. With the weights the reference uses, the plain
    // alternating fit is exact coordinate descent on one objective and cannot climb.
    double ScaleFromSums(double num, double den, double &info) {
        const double G = den > 0.0 ? num / den : NAN;
        info = den;
        return std::isfinite(G) ? std::max(0.0, G) : 1.0;
    }

    double median_of(std::vector<double> &v) {
        std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
        return v[v.size() / 2];
    }

    // Whether the steps of a scaling loop have stopped falling: the median of the pairwise slopes of
    // log(step) over the last SCALING_STALL_WINDOW rounds (Theil-Sen) is not negative. A median, so that
    // one round's jump - the smoothness re-chosen five decades away, on a loop that was falling by a
    // quarter a round - does not end a loop that is still contracting.
    bool StepsStoppedFalling(const std::vector<double> &steps) {
        const int n = SCALING_STALL_WINDOW;
        if (static_cast<int>(steps.size()) < n) return false;
        const double *s = steps.data() + steps.size() - n;
        std::vector<double> slopes;
        for (int i = 0; i < n; ++i)
            for (int j = i + 1; j < n; ++j)
                slopes.push_back(std::log(s[j] / s[i]) / (j - i));
        return median_of(slopes) >= 0.0;
    }

    // Whether every one of the last SCALING_STALL_WINDOW steps fell below the one before it: a loop that is
    // contracting, however slowly.
    bool StepsFalling(const std::vector<double> &steps) {
        const int n = SCALING_STALL_WINDOW;
        if (static_cast<int>(steps.size()) < n) return false;
        for (size_t i = steps.size() - n + 1; i < steps.size(); ++i)
            if (!(steps[i] < steps[i - 1])) return false;
        return true;
    }
}

RotationScaleMerge::RotationScaleMerge(const DiffractionExperiment &experiment,
                                       std::vector<IntegrationOutcome> &partial_outcomes,
                                       std::optional<UnitCell> reference_cell,
                                       int scaling_iterations,
                                       size_t nthreads, Logger &logger,
                                       std::function<void(const std::string &)> observation_dump)
    : x(experiment), partials_out(partial_outcomes), reference_cell(std::move(reference_cell)),
      nthreads(nthreads == 0 ? AvailableCpus() : nthreads), logger(&logger),
      observation_dump(std::move(observation_dump)) {
    const auto s = x.GetScalingSettings();
    min_partiality = s.GetMinPartiality();
    d_min_limit = s.GetHighResolutionLimit_A();
    d_max_scale = s.GetLowResolutionLimit_A();
    merge_friedel = s.GetMergeFriedel();
    capture_uncertainty_coeff = s.GetCaptureUncertaintyCoeff();
    min_captured_fraction = s.GetMinCapturedFraction();
    if (const auto gon = x.GetGoniometer(); gon.has_value())
        max_frame_gap = RockingEventFrameGap(gon->GetWedge_deg());
    min_cc_for_image = s.GetMinCCForImage();
    search_min_zeta = s.GetSearchMinZeta();
    reject_nsigma = s.GetOutlierRejectNsigma();
    reject_outliers = reject_nsigma > 0.0;
    rfree_fraction = s.GetRfreeFraction();
    scale_fulls = s.GetScaleFulls();
    // Decay + absorption correction surfaces are one master toggle (on by default; both cross-validated,
    // so a no-op when their systematic is absent).
    refine_decay_b = s.GetCorrectionSurfaces();
    segments = s.GetSweepSegments();
    absorption_iter = s.GetCorrectionSurfaces() ? s.GetAbsorptionIter() : 0;
    modulation_iter = s.GetCorrectionSurfaces() ? s.GetAbsorptionIter() : 0;
    relative_b_deg = s.GetRelativeBDegrees();   // per-batch relative-B batch width (0 = off)
    scaling_iter = std::max(1, scaling_iterations);
    resolution_cutoff_method = s.GetResolutionCutoff();
    resolution_cc_target = s.GetResolutionCCTarget();
    report_shell_count = s.GetReportShellCount();
    report_range = s.GetReportResolutionRange_A();
    if (const auto forced = s.GetForcedMosaicity(); forced.has_value())
        mosaicity_deg = *forced;
    else
        mosaicity_deg = s.GetDefaultMosaicity();
}

// The frames at either end of a rotation sweep that the beam never reached - a shutter that opened late
// or closed early, a beam that went off - which many sweeps carry. Their reflections are cleared, so
// nothing downstream sees them (the scaling, the merge, the post-refinement, the unmerged file) and the
// sweep reads as ending where the exposure did. Decided per frame, before anything is scaled, and with
// no stretch length: one blank frame at an end is as blank as twenty.
//
// Two things have to hold of such a frame, and each is read off its own integrated reflections.
//
// It recorded no diffraction. The reflections are counted by sign: those standing more than
// BLANK_TAIL_SIGMA above zero and those standing as far below it. Noise puts as many in one tail as in
// the other, however its sigmas are calibrated, so the excess of the upper tail is the diffraction the
// frame recorded, and the two counts are its own Poisson variance. Counted, not averaged: a mean I/sigma
// is carried by the many weak reflections, where a slight bias of the background estimate cancels what
// the few strong ones say - measured, the tail of a crystal leaving the beam read a mean below zero
// while its frames still correlated 0.3 with the merge, and a frame the shutter half exposed read as
// blank as one it never opened on. The frame has no diffraction when its excess is within
// BLANK_TAIL_SIGMA standard errors of zero AND that band lies wholly below the same band around the
// run's typical frame. The first alone would trim every frame of a crystal too weak for one frame to
// show it; the second makes a run that cannot tell a blank frame from a typical one trim nothing.
//
// And there was no beam: its background - the incident flux, see MeasureIncidentFlux - is nearer to none
// than to the run's typical frame. That is what separates a shutter from a crystal that has left the
// beam, which records no diffraction either but still scatters the beam into the background. Those are
// a finding about the crystal, and stay for the sweep ledger to report.
//
// A frame that recorded anything - partly exposed, the tail of a crystal leaving the beam - stays, for
// the scaling and the sweep ledger to judge as they judge any other. Only from the ends inward: a frame
// inside the sweep without beam is news, and is left to the ledger too. A frame with nothing integrated
// on it (missing from disk, not processed) is walked past and not counted.
namespace {
    constexpr double BLANK_TAIL_SIGMA = 3.0;
}

SweepEndTally TallySweepEnd(const IntegrationOutcome &outcome) {
    SweepEndTally t;
    for (const auto &r : outcome.reflections) {
        if (std::isfinite(r.I) && std::isfinite(r.sigma) && r.sigma > 0.0f) {
            t.upper += r.I > BLANK_TAIL_SIGMA * r.sigma;
            t.lower += r.I < -BLANK_TAIL_SIGMA * r.sigma;
        }
        if (std::isfinite(r.bkg)) { t.bkg_sum += r.bkg; ++t.bkg_n; }
    }
    return t;
}

std::pair<int, int> TrimBlankSweepEnds(std::vector<IntegrationOutcome> &outcomes, size_t nthreads) {
    std::vector<SweepEndTally> tally(outcomes.size());
    ParallelFor(static_cast<int>(outcomes.size()), nthreads, [&](int f) { tally[f] = TallySweepEnd(outcomes[f]); });
    return TrimBlankSweepEnds(outcomes, tally);
}

std::pair<int, int> TrimBlankSweepEnds(std::vector<IntegrationOutcome> &outcomes,
                                       const std::vector<SweepEndTally> &tally) {
    const int n = static_cast<int>(outcomes.size());
    std::vector<int64_t> upper(n, 0), lower(n, 0);
    std::vector<double> bkg(n, 0.0);
    for (int f = 0; f < n; ++f) {
        upper[f] = tally[f].upper;
        lower[f] = tally[f].lower;
        if (tally[f].bkg_n > 0) bkg[f] = tally[f].bkg_sum / tally[f].bkg_n;
    }
    std::vector<double> excess, tails, background;
    for (int f = 0; f < n; ++f)
        if (!outcomes[f].reflections.empty()) {
            excess.push_back(static_cast<double>(upper[f] - lower[f]));
            tails.push_back(static_cast<double>(upper[f] + lower[f]));
            background.push_back(bkg[f]);
        }
    if (excess.empty())
        return {0, 0};
    auto median = [](std::vector<double> &v) {
        std::nth_element(v.begin(), v.begin() + v.size() / 2, v.end());
        return v[v.size() / 2];
    };
    const double typical = median(excess);
    const double typical_band = BLANK_TAIL_SIGMA * std::sqrt(median(tails));
    const double typical_bkg = median(background);
    auto blank = [&](int f) {
        const double e = static_cast<double>(upper[f] - lower[f]);
        const double band = BLANK_TAIL_SIGMA * std::sqrt(static_cast<double>(upper[f] + lower[f]));
        return e <= band && e + band < typical - typical_band && bkg[f] < typical_bkg - bkg[f];
    };
    auto walk = [&](int from, int step) {
        int cleared = 0;
        for (int f = from; f >= 0 && f < n && (outcomes[f].reflections.empty() || blank(f)); f += step)
            if (!outcomes[f].reflections.empty()) {
                outcomes[f].reflections.clear();
                ++cleared;
            }
        return cleared;
    };
    const int at_start = walk(0, 1);
    return {at_start, walk(n - 1, -1)};
}

// Measure the incident flux per frame from the per-frame mean of the integrator's background estimate,
// so it can be divided out of the scale before anything is fitted.
//
// The beam is not constant. On a large-bandwidth source it oscillates by ~10% with a period of a few
// frames, and the per-frame scale G cannot follow that: G is smoothed over --smooth-g degrees (5 by
// default, tens of frames), and the refit on fulls happens only AFTER the partials of one rocking event
// have been summed, so it removes an event's mean flux but not the spread between the frames inside it.
// Background under a reflection is proportional to the incident flux, so the frame's mean background
// measures the flux directly, from data that is already here.
//
// It enters through prescaling_corr, the numerator of corr = prescaling_corr / (partiality * G), which is exactly the scale
// factor - so it applies on the host and on the GPU alike, and the IRLS fits only what is left. The
// proxy is not flux alone: a growing ice ring, a shadow drifting across the detector or absorption
// changing with the goniometer angle also move the background. Those are all SLOW, and what they put in
// here the fitted G takes back out, because smoothing leaves G its low frequencies. Only the fast part -
// the part no smoothed per-frame scale can represent anyway - is taken on trust.
//
// Neither half of this costs a pass over the observations of its own: the per-frame mean background is
// accumulated by the ingest fill loop, which already reads every reflection, and the division into prescaling_corr
// rides on the finiteness pass that follows it.
void RotationScaleMerge::MeasureIncidentFlux(const std::vector<double> &mean_bkg) {
    frame_flux.assign(n_frames, 1.0);

    // Collected in frame order, serially: it is one value per frame, and the median only depends on
    // the set, but keeping the order removes the question.
    std::vector<double> finite;
    finite.reserve(n_frames);
    for (int f = 0; f < n_frames; ++f)
        if (std::isfinite(mean_bkg[f])) finite.push_back(mean_bkg[f]);
    if (finite.empty())
        return;

    // Gauge: the run median. Only the frame-to-frame RATIO matters - a constant factor is degenerate
    // with the overall scale.
    const size_t mid = finite.size() / 2;
    std::nth_element(finite.begin(), finite.begin() + mid, finite.end());
    const double median = finite[mid];
    for (int f = 0; f < n_frames; ++f)
        if (std::isfinite(mean_bkg[f])) frame_flux[f] = mean_bkg[f] / median;
}

void RotationScaleMerge::Ingest() {
    IngestHost();
    IngestDevice();
}

void RotationScaleMerge::IngestHost() {
    // The engine's calls sit by its card, as the image loop's workers do: on the card's NUMA node, so
    // the copies to it stay on that socket. Only for the call - the caller goes on to other work - and
    // the threads the engine starts itself are given the process's CPUs back (RestoreThreadAffinity).
    const ScopedGpuPin pin(gpu_device);
    TimingMark mark(*logger, "rsm ingest");
    scale_partials_choice.reset();
    n_frames = static_cast<int>(partials_out.size());
    if (frame_limit >= 0) n_frames = std::min(n_frames, frame_limit);
    partials_released = false;
    resident_ingest = false;
    if (ingested_mosaicity.empty())
        for (const auto &o : partials_out)
            ingested_mosaicity.push_back(o.mosaicity_deg);
    frame_segment.clear();
    if (!segments.empty()) {
        frame_segment.assign(n_frames, -1);
        int32_t next = 0;
        for (size_t k = 0; k < segments.size(); ++k) {
            const SweepSegment &seg = segments[k];
            if (seg.first_frame != next || seg.n_frames <= 0 || seg.first_frame + seg.n_frames > n_frames)
                throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                                      "RotationScaleMerge: the sweep segments do not cover the frames in order");
            for (int32_t f = seg.first_frame; f < seg.first_frame + seg.n_frames; ++f)
                frame_segment[f] = static_cast<int32_t>(k);
            next = seg.first_frame + seg.n_frames;
        }
        if (next != n_frames)
            throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                                  "RotationScaleMerge: the sweep segments do not cover the frames in order");
    }
    StartRockingWidthFit();
#ifdef JFJOCH_USE_CUDA
    // Probed before the observations are built: whether the build lays down the full Obs array or
    // only the ingest arrays depends on whether the device pipeline will be active.
    gpu_ = std::make_unique<RotationScaleMergeGPU>(gpu_device);
    gpu_active_ = gpu_->Available() && !scale_on_cpu_ && segments.empty();
    resident_ingest = gpu_active_ && !observation_dump;
#endif

    data_first = 0;
    const auto no_data = [&](int f) {
        return partials_out[f].reflections.empty() && !(f < static_cast<int>(taken_out.frames.size()) && taken_out.frames[f]);
    };
    while (data_first < n_frames && no_data(data_first)) ++data_first;
    data_last = n_frames - 1;
    while (data_last >= 0 && no_data(data_last)) --data_last;

    frame_cell_ok.assign(n_frames, 1);
    g_partial.assign(n_frames, 1.0);
    const float dist_tol = x.GetIndexingSettings().GetUnitCellDistTolerance();
    const float ang_tol = x.GetIndexingSettings().GetUnitCellAngleTolerance_deg();
    if (resident_ingest) {
        // The reflections are read on the card (IngestOnDevice); here only the per-frame cells.
        if (reference_cell)
            for (int o = 0; o < n_frames; ++o)
                frame_cell_ok[o] = partials_out[o].latt.GetUnitCell().is_close(*reference_cell, dist_tol, ang_tol)
                                   ? 1 : 0;
        return;
    }

    size_t total = 0;
    for (int o = 0; o < n_frames; ++o) total += partials_out[o].reflections.size();

    // Where each frame's slice of the key array starts. Every reflection of a frame becomes one key, so
    // this is known before anything is read - which is what lets the sweep below hand a frame to each
    // thread instead of appending, frame after frame, on one.
    std::vector<int32_t> src_start(n_frames, 0);
    {
        int32_t at = 0;
        for (int o = 0; o < n_frames; ++o) {
            src_start[o] = at;
            at += static_cast<int32_t>(partials_out[o].reflections.size());
        }
    }

    // The per-frame mean background - the incident-flux meter, see MeasureIncidentFlux - is
    // accumulated here rather than in a pass of its own. One frame is still summed in its own order,
    // which is what keeps the mean bit-exact.
    std::vector<double> mean_bkg(n_frames, NAN);

    // The histogram of h that the sort below buckets by comes out of the same sweep, counted per chunk
    // of frames over every h a key can hold (the key stores h as int16_t), so no sweep of its own is
    // needed to find the range first. The fat Obs is NOT built here: the resolution range test below
    // throws most of it away on a crystal that integrates far past what it merges, and eighty bytes
    // written for an observation nothing can ever merge is eighty bytes of pure waste. Only the
    // survivors are built, from the source reflections, once the runs are known.
    const int nt = static_cast<int>(std::clamp<size_t>(nthreads, 1, std::max(1, n_frames)));
    const int chunk = (n_frames + nt - 1) / nt;   // the split ParallelChunks makes
    constexpr int H_ALL = 1 << 16;
    const auto h_bin = [](int32_t h) { return static_cast<int16_t>(h) + 32768; };
    std::vector<std::vector<int32_t>> hist(nt, std::vector<int32_t>(H_ALL, 0));
    ParallelChunks(n_frames, nthreads, [&](int lo, int hi) {
        std::vector<int32_t> &h_count = hist[lo / chunk];
        for (int o = lo; o < hi; ++o) {
            if (reference_cell) {
                const auto cell = partials_out[o].latt.GetUnitCell();
                frame_cell_ok[o] = cell.is_close(*reference_cell, dist_tol, ang_tol) ? 1 : 0;
            }
            double bkg_sum = 0.0;
            int bkg_n = 0;
            for (const auto &r : partials_out[o].reflections) {
                if (std::isfinite(r.bkg) && r.bkg > 0.0f) { bkg_sum += r.bkg; ++bkg_n; }
                h_count[h_bin(r.h)]++;
            }
            if (bkg_n > 0) mean_bkg[o] = bkg_sum / bkg_n;
        }
    });

    // Fulls of several sweeps carry each sweep's own background: not one flux meter, so the per-frame
    // scale alone takes the flux.
    if (segments.empty())
        MeasureIncidentFlux(mean_bkg);
    else
        frame_flux.assign(n_frames, 1.0);

    // The occupied range of h, which is the buckets the sort works on.
    int b_lo = H_ALL, b_hi = -1;
    for (int t = 0; t < nt; ++t)
        for (int b = 0; b < H_ALL; ++b)
            if (hist[t][b] > 0) { b_lo = std::min(b_lo, b); b_hi = std::max(b_hi, b); }
    if (b_hi < b_lo) b_lo = b_hi = h_bin(0);   // no observations

    // Sort ONCE by (raw h,k,l, image_number) and split into raw-hkl runs. This is the one expensive sort;
    // both the 3D combine (event split) and the per-space-group ASU grouping reuse this order.
    //
    // The observation's own index is the last key, which makes the order TOTAL. Two observations can
    // genuinely share (h,k,l) and image_number: the predictor emits both intersections of a
    // reflection's rotation circle with the Ewald sphere, and near the blind region the two are close
    // enough in angle that both land on the same frame. Without a final key their relative order was
    // whatever the sort happened to produce, and the combine reads it - it takes unscaled from the first
    // member of an event, and its per-event sums are floating point. Ordering them by arrival makes
    // the result independent of the sort algorithm, which is what lets the order be reproduced by a
    // faster one.
    const auto key_less = [](const SortKey &a, const SortKey &b) {
        if (a.h != b.h) return a.h < b.h;
        if (a.k != b.k) return a.k < b.k;
        if (a.l != b.l) return a.l < b.l;
        if (a.image_number != b.image_number) return a.image_number < b.image_number;
        return a.idx < b.idx;
    };
    // One key array, scattered into its h bucket straight from the source reflections. The buckets are
    // counted per chunk of FRAMES first; a frame's reflections are consecutive in the key numbering, so
    // the chunks are consecutive index ranges and the scatter lands each bucket in index order - the
    // same array an index-order copy scattered afterwards gave, without that copy (24 bytes a partial,
    // gigabytes on a long axis, at the top of the pass's memory). A plain array: the scatter writes every
    // key, so the zeroing a sized vector does first - on one thread - would only be overwritten.
    std::unique_ptr<SortKey[]> keys(new SortKey[total]);
    {
        // Bucket by h first, then sort each bucket. h is the comparator's leading key, so the sorted
        // array is exactly the buckets laid end to end - and because the order is total (see above)
        // the permutation is the one a single std::sort produces, whichever algorithm gets there.
        // That is what makes this checkable: the output is byte-identical, not merely equivalent.
        const int H = b_hi - b_lo + 1;

        // Where each chunk writes each bucket: buckets in order, and within a bucket the chunks in
        // frame order, so the scatter below is stable and lands in original order inside a bucket.
        std::vector<int32_t> bstart(H + 1, 0);
        int32_t acc = 0;
        for (int b = 0; b < H; ++b) {
            bstart[b] = acc;
            for (int t = 0; t < nt; ++t) {
                const int32_t c = hist[t][b_lo + b];
                hist[t][b_lo + b] = acc;
                acc += c;
            }
        }
        bstart[H] = acc;

        ParallelChunks(n_frames, nthreads, [&](int lo, int hi) {
            std::vector<int32_t> fill = hist[lo / chunk];
            for (int o = lo; o < hi; ++o) {
                int32_t at = src_start[o];
                for (const auto &r : partials_out[o].reflections) {
                    keys[fill[h_bin(r.h)]++] = SortKey{static_cast<int16_t>(r.h), static_cast<int16_t>(r.k),
                                                        static_cast<int16_t>(r.l), r.image_number, at, r.d};
                    ++at;
                }
            }
        });

        // Largest bucket first: the tail of this is one bucket, so it should be the big one.
        std::vector<int> order(H);
        std::iota(order.begin(), order.end(), 0);
        std::sort(order.begin(), order.end(), [&](int a, int b) {
            return (bstart[a + 1] - bstart[a]) > (bstart[b + 1] - bstart[b]);
        });
        ParallelFor(H, nthreads, [&](int oi) {
            const int b = order[oi];
            std::sort(keys.get() + bstart[b], keys.get() + bstart[b + 1], key_less);
        });

        // The runs never cross an h boundary, so each bucket owns its own and they can be counted,
        // scanned and written without touching each other. Sizing the arrays from the count also
        // removes the repeated growth the push_backs paid for.
        std::vector<int32_t> nruns(H, 0);
        ParallelFor(H, nthreads, [&](int b) {
            int c = 0;
            for (int i = bstart[b]; i < bstart[b + 1]; ) {
                int j = i;
                while (j < bstart[b + 1] && keys[j].h == keys[i].h && keys[j].k == keys[i].k
                       && keys[j].l == keys[i].l) ++j;
                ++c;
                i = j;
            }
            nruns[b] = c;
        });
        std::vector<int32_t> run_base(H + 1, 0);
        for (int b = 0; b < H; ++b) run_base[b + 1] = run_base[b] + nruns[b];
        const int n_runs = run_base[H];

        rawrun_start.resize(n_runs); rawrun_count.resize(n_runs);
        rawrun_h.resize(n_runs); rawrun_k.resize(n_runs); rawrun_l.resize(n_runs);
        rawrun_d.resize(n_runs);
        ParallelFor(H, nthreads, [&](int b) {
            int at = run_base[b];
            for (int i = bstart[b]; i < bstart[b + 1]; ) {
                const SortKey k0 = keys[i];
                int j = i;
                float d = NAN;
                while (j < bstart[b + 1]) {
                    if (keys[j].h != k0.h || keys[j].k != k0.k || keys[j].l != k0.l) break;
                    if (!std::isfinite(d)) {
                        const float dj = keys[j].d;   // resolution: only until one is usable
                        if (std::isfinite(dj) && dj > 0.0f) d = dj;
                    }
                    ++j;
                }
                rawrun_start[at] = i;
                rawrun_count[at] = j - i;
                rawrun_h[at] = k0.h; rawrun_k[at] = k0.k; rawrun_l[at] = k0.l;
                rawrun_d[at] = d;
                ++at;
                i = j;
            }
        });
    }
    // Pre-combined fulls have no rocking geometry left to smooth or to recompute a partiality from.
    BuildInRangeObservations(keys, static_cast<int>(total),
                             segments.empty() ? SmoothedFrameGeometry() : SmoothedGeometry{});
    rawrun_group.assign(rawrun_start.size(), -1);
    logger->Info("RotationScaleMerge: ingested {} partial observations from {} frames ({} distinct hkl)",
                n_partials_obs, n_frames, rawrun_start.size());

    if (segments.empty()) {
        SmoothMosaicityAndPartiality();
    } else {
        ingest_zeta.reset();
        ingest_d.reset();
    }
    ParallelChunks(static_cast<int>(partials.size()), ThreadsForWork(partials.size(), nthreads),
                   [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i)
            partials[i].partiality = ingest_partiality[i];
    });

    // The corr every pass starts from (see the header) was filled by the build, straight from the
    // source reflections, and brought to the recomputed partiality by the smoothing.
    rocking_event_frames_at_start = -1;
}

#ifdef JFJOCH_USE_CUDA
// The resident path's ingest. The reflections go to the card frame by frame, and the card measures the
// per-frame background, sorts, cuts the raw-hkl runs and drops what the resolution range excludes
// (RotationScaleMergeGPU::IngestUpload .. IngestSort); once the scaling is known to fit, the observations
// the cut kept are taken from them on the card, or from a second upload where the first could not stay
// (IngestObservations) - the observations, the runs
// and the order of each that BuildInRangeObservations lays down on the host, to the bit, and left where
// the device pipeline reads them. The geometry smoothing then runs here on what the card hands back.
void RotationScaleMerge::IngestOnDevice() {
    std::vector<const Reflection *> refl(n_frames);
    std::vector<int32_t> count(n_frames);
    size_t n_reflections = 0;
    for (int o = 0; o < n_frames; ++o) {
        refl[o] = partials_out[o].reflections.data();
        count[o] = static_cast<int32_t>(partials_out[o].reflections.size());
        n_reflections += count[o];
    }
    if (ScaleOnCPUWhereSortTooLarge(n_reflections))
        return;
    TimingMark upload_mark(*logger, "rsm ingest upload");
    gpu_->IngestUpload(n_frames, refl.data(), count.data(), nthreads);
    upload_mark.Stop();
    TimingMark sort_mark(*logger, "rsm ingest sort");
    std::vector<double> mean_bkg(n_frames);
    gpu_->IngestMeanBackground(mean_bkg.data());
    MeasureIncidentFlux(mean_bkg);
    const int n = gpu_->IngestSort(d_min_limit, std::nullopt);
    n_partials_obs = n;
    RotationScaleMergeGPU::IngestLayout layout;
    gpu_->IngestGetLayout(layout);
    ingest_reflections = static_cast<size_t>(layout.n_reflections);
    ingest_runs = static_cast<size_t>(layout.n_runs_all);
    sort_mark.Stop();
    TimingMark smoothing_mark(*logger, "rsm ingest smoothing");
    frame_start = std::move(layout.frame_start);
    frame_count = std::move(layout.frame_count);
    rawrun_start = std::move(layout.run_start);
    rawrun_count = std::move(layout.run_count);
    rawrun_h = std::move(layout.run_h);
    rawrun_k = std::move(layout.run_k);
    rawrun_l = std::move(layout.run_l);
    rawrun_d = std::move(layout.run_d);
    // The scaling's footprint is known from here on: where the card cannot take it, the card's work
    // ends before a single observation is on it.
    if (ScaleOnCPUWhereTooLarge())
        return;
    std::unique_ptr<TimingMark> sub_mark;
    auto sub = [&](const char *n) { sub_mark.reset(); sub_mark = std::make_unique<TimingMark>(*logger, std::string("rsm/i ") + n); };
    sub("observations");
    auto pos = std::make_shared<ObsPosition>();
    pos->px.resize(n); pos->py.resize(n);
    gpu_->IngestObservations(refl.data(), count.data(), nthreads, frame_flux.data(),
                             d_max_scale ? static_cast<float>(*d_max_scale) : INFINITY, pos->px.data(), pos->py.data());
    obs_position = std::move(pos);

    sub("geometry");
    const SmoothedGeometry sg = SmoothedFrameGeometry();
    int64_t n_resolved = 0;
    if (sg.half > 0) {
        RotationScaleMergeGPU::DeltaPhiFrame g;
        g.recip.assign(9 * static_cast<size_t>(n_frames), 0.0f);
        g.ok = sg.ok;
        for (int o = 0; o < n_frames; ++o)
            if (sg.ok[o])
                for (int j = 0; j < 3; ++j) {
                    g.recip[9 * o + 3 * j] = sg.recip[o][j].x;
                    g.recip[9 * o + 3 * j + 1] = sg.recip[o][j].y;
                    g.recip[9 * o + 3 * j + 2] = sg.recip[o][j].z;
                }
        const auto put = [](float *v, const Coord &c) { v[0] = c.x; v[1] = c.y; v[2] = c.z; };
        put(g.S0, sg.S0); put(g.m1, sg.m1); put(g.m2, sg.m2); put(g.m3, sg.m3);
        g.m2_S0 = sg.m2_S0;
        g.m3_S0 = sg.m3_S0;
        n_resolved = gpu_->IngestDeltaPhi(g);
        logger->Info("Smoothed per-frame geometry over +-{} frames (chosen by cross-validation); "
                     "recomputed delta_phi for {} of {} partials", sg.half, n_resolved, n);
    }
    if (n < layout.n_reflections)
        logger->Info("RotationScaleMerge: dropped {} of {} observations ({} of {} distinct hkl) outside the "
                    "requested resolution range - nothing downstream could have merged them",
                    layout.n_reflections - n, layout.n_reflections,
                    layout.n_runs_all - static_cast<int>(rawrun_start.size()), layout.n_runs_all);
    rawrun_group.assign(rawrun_start.size(), -1);
    logger->Info("RotationScaleMerge: ingested {} partial observations from {} frames ({} distinct hkl)",
                n_partials_obs, n_frames, rawrun_start.size());

    // SmoothMosaicityAndPartiality on the card: the events relaid, the mosaicity smoothed here, the
    // partiality recomputed from it. RockingEventFrames reads the corr as integrated, so it is taken
    // before the recompute moves it.
    sub("partiality");
    const auto gon = x.GetGoniometer();
    if (const double increment_deg = gon ? gon->GetIncrement_deg() : 0.0; std::fabs(increment_deg) > 0.0) {
        int64_t n_events = 0, n_relaid = 0;
        gpu_->IngestRelayEvents(increment_deg, max_frame_gap, n_events, n_relaid);
        logger->Info("One exact-Bragg angle per rocking event: {} events, {} partials relaid", n_events, n_relaid);
    }
    SmoothMosaicity();
    std::vector<int32_t> hist(n_frames + 2);
    gpu_->IngestRockingHistogram(max_frame_gap, hist.data());
    rocking_event_frames_at_ingest = MedianEventSpan(hist, &rocking_events_at_ingest);
    const double wedge = gon ? std::fabs(gon->GetWedge_deg()) : 0.0;
    const double bandwidth_sigma = x.GetBandwidthFWHM().value_or(0.0f) / 2.3548;
    // The widths carried beside the single one (UseRockingWidth): each partial's partiality under each, the
    // single width's last, as applied.
    if (rocking_width.n_events > 0) {
        rocking_partiality = std::make_shared<std::vector<std::vector<float>>>(3, std::vector<float>(n));
        gpu_->IngestPartiality(mos_smooth.data(), wedge, bandwidth_sigma, x.GetWavelength_A() / 2.0,
                               rocking_width.rho.kappa, rocking_width.rho.rlp_sigma_recipA,
                               (*rocking_partiality)[1].data());
        gpu_->IngestPartiality(mos_smooth.data(), wedge, bandwidth_sigma, x.GetWavelength_A() / 2.0,
                               rocking_width.kappa_rho.kappa, rocking_width.kappa_rho.rlp_sigma_recipA,
                               (*rocking_partiality)[2].data());
    }
    gpu_->IngestPartiality(mos_smooth.data(), wedge, bandwidth_sigma, x.GetWavelength_A() / 2.0);
    if (rocking_partiality)
        gpu_->IngestPartiality(mos_smooth.data(), wedge, bandwidth_sigma, x.GetWavelength_A() / 2.0, 1.0, 0.0,
                               (*rocking_partiality)[0].data());
    logger->Info("Recomputed partiality from frame-order-smoothed mosaicity");
    corr_ingested.resize(n);
    gpu_->IngestFinish(corr_ingested.data());
    if (rocking_partiality)
        corr_single_width = std::make_shared<const std::vector<float>>(corr_ingested);
}

// The scaling's footprint on the card is known once the ingest has counted the observations and the
// distinct hkl, before anything is scaled. Where it is clearly more than the card can take, the run
// scales on the CPU - decided here, once, on the card's total memory, so the answer depends on the card
// but not on the moment.
bool RotationScaleMerge::ScaleOnCPUWhereTooLarge() {
    return ScaleOnCPUWhereOverCard(GPUScalingPeakBytes(), fmt::format("scaling {} observations of {} distinct hkl",
                                                                      n_partials_obs, rawrun_start.size()));
}

// Before the sort no observation is on the card yet, nor is it known how many there are: what the sort
// and the cut hold (IngestUpload .. IngestSort), measured at 32 bytes per reflection, or 20 and 56 per
// raw-hkl run where the runs are many - 48 per reflection with half as many runs as reflections, the
// most measured being 0.47 - and the two staging buffers. A set that the card cannot even sort scales
// on the CPU without touching the card.
bool RotationScaleMerge::ScaleOnCPUWhereSortTooLarge(size_t n_reflections) {
    constexpr size_t SORT_BYTES_PER_REFLECTION = 48, STAGING_BYTES = size_t(128) << 20;
    return ScaleOnCPUWhereOverCard(SORT_BYTES_PER_REFLECTION * n_reflections + STAGING_BYTES,
                                   fmt::format("sorting {} reflections", n_reflections));
}

bool RotationScaleMerge::ScaleOnCPUWhereOverCard(size_t bytes, const std::string &what) {
    const size_t card = get_gpu_total_memory(gpu_device);
    if (bytes <= CPU_SCALING_ABOVE_CARD_FRACTION * card)
        return false;
    logger->Warning("RotationScaleMerge: {} on the GPU needs about {:.1f} GB, over {:.0f}% of the card's {:.1f} GB "
                    "- scaling on the CPU instead", what, bytes / 1e9, 100.0 * CPU_SCALING_ABOVE_CARD_FRACTION,
                    card / 1e9);
    scale_on_cpu_ = true;
    gpu_active_ = false;
    return true;
}
#endif

bool RotationScaleMerge::OnGPU() const {
#ifdef JFJOCH_USE_CUDA
    return gpu_active_;
#else
    return false;
#endif
}

size_t RotationScaleMerge::GPUScalingPeakBytes() const {
    // The device scaling's peak from this decision on - the observations taken from the reflections
    // (IngestObservations) included, the sort before it not - fitted to the engine's device buffers
    // measured at their peak on fourteen engines of five large data sets (23-123 M observations,
    // 1.6-15 M distinct hkl): within 10% on each, the furthest under a P1 merge of a large cell. Unlike
    // DeviceBytes, an estimate and not an upper bound - it decides where the GPU clearly cannot take the
    // scaling.
    constexpr size_t PEAK_BYTES_PER_OBS = 51, PEAK_BYTES_PER_HKL = 98;
    return PEAK_BYTES_PER_OBS * static_cast<size_t>(n_partials_obs) + PEAK_BYTES_PER_HKL * rawrun_start.size();
}

size_t RotationScaleMerge::DeviceBytes() const {
    // What each costs at the peak: an observation's arrays, and its group CSR until the combine; a full's
    // arrays with its error-model sample, or with the surface terms; an hkl's raw run and its ASU group's
    // sums. Fitted as an upper bound to the engine's device buffers measured at their peak on fourteen
    // engines of five large data sets (23-123 M observations): up to 15% over. The events are counted
    // on the device path's ingest; elsewhere every observation may be an event of its own.
    constexpr size_t BYTES_PER_OBS = 53, BYTES_PER_EVENT = 30, BYTES_PER_HKL = 86;
    const auto events = static_cast<size_t>(resident_ingest ? rocking_events_at_ingest : n_partials_obs);
    const size_t bytes = BYTES_PER_OBS * static_cast<size_t>(n_partials_obs) + BYTES_PER_EVENT * events
                         + BYTES_PER_HKL * rawrun_start.size();
    // The resident ingest's own peak, over every reflection read and every run before the resolution
    // cut, measured on the same engines: the observations taken from the reflections hold the
    // observation arrays, the place the cut gave each reflection and the runs it kept, 55 to 67 bytes
    // per reflection; the sort and the cut before them 32 per reflection and 56 per run. The two 64 MB
    // staging buffers beside either.
    constexpr size_t INGEST_BYTES_PER_REFLECTION = 55, INGEST_BYTES_PER_RUN = 42;
    constexpr size_t INGEST_STAGING_BYTES = size_t(160) << 20;
    const size_t ingest = INGEST_BYTES_PER_REFLECTION * ingest_reflections + INGEST_BYTES_PER_RUN * ingest_runs
                          + INGEST_STAGING_BYTES;
    return std::max(bytes + bytes / 5, ingest);
}

namespace {
    // The host bytes the ingest holds per partial from then on: the corr every Run starts from and, with
    // the GPU resident, the predicted position the fulls are given; on the host, the partial itself, the
    // raw-hkl order, the finiteness mask and the ASU grouping's three per-partial arrays. Per raw-hkl run:
    // its start, count, h, k, l, d and group.
    constexpr size_t HOST_INGEST_BYTES_PER_PARTIAL_GPU = 3 * sizeof(float);
    constexpr size_t HOST_INGEST_BYTES_PER_RUN = 7 * sizeof(int32_t);
    // What one merge holds on the host at its peak, per rocking event (a full each at most: the full, its
    // download staging and the merge's per-full fields), per distinct hkl (an ASU group and a merged
    // reflection each at most: the merge's per-group accumulators, R_meas sums and their staging, the ISa
    // scatter, the merged reflection), and per partial where the engine scales on the host (the scaling
    // loop's copies of the partials and the memo of their corr).
    constexpr size_t HOST_MERGE_BYTES_PER_EVENT = 190, HOST_MERGE_BYTES_PER_HKL = 420;
    constexpr size_t HOST_MERGE_BYTES_PER_PARTIAL_CPU = 65;
}

size_t RotationScaleMerge::HostIngestBytes() const {
    constexpr size_t PER_PARTIAL_CPU = sizeof(PartialObs) + sizeof(float) + sizeof(uint8_t) + 4 * sizeof(int32_t);
    const size_t per_partial = OnGPU() ? HOST_INGEST_BYTES_PER_PARTIAL_GPU : PER_PARTIAL_CPU;
    return per_partial * static_cast<size_t>(n_partials_obs) + HOST_INGEST_BYTES_PER_RUN * rawrun_start.size();
}

size_t RotationScaleMerge::HostMergeBytes() const {
    // The device path's ingest counted the rocking events; without it every partial may be one.
    const auto events = static_cast<size_t>(rocking_events_at_ingest > 0 ? rocking_events_at_ingest : n_partials_obs);
    return HOST_MERGE_BYTES_PER_EVENT * events + HOST_MERGE_BYTES_PER_HKL * rawrun_start.size()
           + (OnGPU() ? 0 : HOST_MERGE_BYTES_PER_PARTIAL_CPU * static_cast<size_t>(n_partials_obs));
}

size_t RotationScaleMerge::HostBytesPerObservation(bool on_gpu) {
    constexpr size_t PER_PARTIAL_CPU = sizeof(PartialObs) + sizeof(float) + sizeof(uint8_t) + 4 * sizeof(int32_t)
                                       + HOST_MERGE_BYTES_PER_PARTIAL_CPU;
    return (on_gpu ? HOST_INGEST_BYTES_PER_PARTIAL_GPU : PER_PARTIAL_CPU) + HOST_MERGE_BYTES_PER_EVENT;
}

size_t RotationScaleMerge::HostBytesBound(size_t n_reflections, bool on_gpu) {
    return (HostBytesPerObservation(on_gpu) + HOST_INGEST_BYTES_PER_RUN + HOST_MERGE_BYTES_PER_HKL) * n_reflections;
}

std::unique_ptr<RotationScaleMerge> RotationScaleMerge::CloneIngest(int device, Logger &log) const {
    TimingMark mark(*logger, "rsm ingest copy");
    std::unique_ptr<RotationScaleMerge> c(new RotationScaleMerge(*this));
    c->logger = &log;
    c->gpu_device = device;
    c->write_back_per_frame_scale = false;
    c->may_take_out = false;   // the outcomes are the original's (TakenOut)
#ifdef JFJOCH_USE_CUDA
    if (gpu_)
        c->gpu_ = std::make_unique<RotationScaleMergeGPU>(device);
#endif
    return c;
}

void RotationScaleMerge::IngestDevice(const RotationScaleMerge *observations_from) {
    const ScopedGpuPin pin(gpu_device);   // see IngestHost
    TimingMark mark(*logger, "rsm ingest (device)");
#ifdef JFJOCH_USE_CUDA
    if (gpu_active_ && observations_from)
        gpu_->CopyObservationsFrom(*observations_from->gpu_);
    else if (resident_ingest)
        IngestOnDevice();   // decides ScaleOnCPUWhereTooLarge() itself, before its smoothing
    else if (gpu_active_)
        ScaleOnCPUWhereTooLarge();
    // The CPU path builds its observations on the host, so a resident ingest is made again there.
    if (scale_on_cpu_ && resident_ingest) {
        gpu_.reset();
        IngestHost();
    }
    if (gpu_active_ && !resident_ingest && !observations_from) {
        const int n = static_cast<int>(partials.size());
        gpu_->SetPartialsLayout(n, n_frames, frame_start.data(), frame_count.data());
        // Staged in bounded slices: fourteen full-length arrays at once are more than half of the
        // whole Obs payload live again - on a fine-sliced long axis that transient alone is
        // gigabytes - where a slice of them together is under half a gigabyte whatever the run.
        // One slice is still a single sweep that reads the whole 80-byte struct once and writes
        // every field's slot, split straight over the range, so the traffic is the one pass the
        // full-length staging paid. Plain arrays, NOT sized vectors: every element is written
        // before it is read, so the value-initialisation a sized vector performs is memory faulted
        // in on one thread and overwritten on the next line.
        using F = RotationScaleMergeGPU::ObsField;
        constexpr int STAGE_SLICE = 8 << 20;
        const int slice = std::min(std::max(n, 1), STAGE_SLICE);
        constexpr int NFLOAT = 10;
        std::unique_ptr<float[]> fbuf[NFLOAT];
        for (auto &b : fbuf) b.reset(new float[slice]);
        std::unique_ptr<uint8_t[]> flags(new uint8_t[slice]);
        for (int at = 0; at < n; at += slice) {
            const int cnt = std::min(n - at, slice);
            ParallelChunks(cnt, nthreads, [&](int lo, int hi) {
                for (int i = lo; i < hi; ++i) {
                    const PartialObs &o = partials[at + i];
                    const Reflection &r = *o.r;
                    fbuf[0][i] = r.I; fbuf[1][i] = r.sigma; fbuf[2][i] = o.prescaling_corr;
                    fbuf[3][i] = o.partiality; fbuf[4][i] = r.zeta; fbuf[5][i] = o.corr;
                    fbuf[6][i] = r.bkg; fbuf[7][i] = r.var_bkg; fbuf[8][i] = r.image_number;
                    fbuf[9][i] = r.d;
                    flags[i] = static_cast<uint8_t>(Unscaled(r) | (ClippedFlags(r) << 1));   // SetObsFlags
                }
            });
            constexpr F fields[NFLOAT] = {F::I, F::Sigma, F::PrescalingCorr, F::Partiality,
                                          F::Zeta, F::Corr0, F::Bkg, F::VarBkg, F::ImageNumber,
                                          F::D};
            for (int k = 0; k < NFLOAT; ++k)
                gpu_->SetObsField(fields[k], at, cnt, fbuf[k].get());
            gpu_->SetObsFlags(at, cnt, flags.get());
        }
        auto pos = std::make_shared<ObsPosition>();
        pos->px.resize(n); pos->py.resize(n);
        ParallelChunks(n, nthreads, [&](int lo, int hi) {
            for (int i = lo; i < hi; ++i) { pos->px[i] = partials[i].r->predicted_x; pos->py[i] = partials[i].r->predicted_y; }
        });
        obs_position = std::move(pos);
        gpu_->SetRawRuns(static_cast<int>(rawrun_start.size()), static_cast<int>(perm.size()), perm.data(),
                         rawrun_start.data(), rawrun_count.data(),
                         rawrun_h.data(), rawrun_k.data(), rawrun_l.data());
    }
    if (gpu_active_) {
        gpu_->SetFrameCellOk(frame_cell_ok.data());
        logger->Info("RotationScaleMerge: GPU scaling + combine + scale-fulls + merge active");
    }
    // The device now holds every per-obs field the resident pipeline reads: the ingest arrays go.
    // The dump path keeps the full Obs array: the CPU combine is what writes the dump.
    if (resident_ingest)
        partials_released = true;
#endif
    ingest_delta_phi.reset();
    ingest_partiality.reset();
    ingest_image_number.reset();
}

// Build `partials` (and the per-frame CSR, the finiteness mask and `perm`) from the source reflections,
// skipping the observations whose resolution is outside the requested range. See the header for why this
// cannot change any result: a raw hkl outside the range is group -1 in every pass, and skipping WHOLE
// runs on the same per-hkl resolution ComputeAsuGroups tests leaves rawrun_d, the surviving observations
// and their order untouched.
//
// It has to come after the incident flux has been measured (the flux meter is the frame's mean background
// over ALL its reflections) and after the sort (which is what defines a raw-hkl run in the first place).
void RotationScaleMerge::BuildInRangeObservations(std::unique_ptr<SortKey[]> &keys, int n_obs,
                                                  const SmoothedGeometry &sg) {
    const int n_run = static_cast<int>(rawrun_start.size());
    const bool limited = d_min_limit.has_value();

    std::vector<uint8_t> keep_run(n_run, 1);
    // Filled once, with the value the branch below actually wants: a resolution-limited run used to
    // write the whole array as 1 and then immediately write it again as 0.
    std::vector<uint8_t> keep(n_obs, limited ? 0 : 1);
    if (limited) {
        ParallelChunks(n_run, nthreads, [&](int lo, int hi) {
            for (int r = lo; r < hi; ++r) {
                const float d = rawrun_d[r];
                const bool in_range = std::isfinite(d) && d > 0.0f
                        && !(d_min_limit && d < *d_min_limit);
                keep_run[r] = in_range ? 1 : 0;
                if (!in_range) continue;
                const int p0 = rawrun_start[r], p1 = p0 + rawrun_count[r];
                for (int p = p0; p < p1; ++p) keep[keys[p].idx] = 1;   // distinct runs own disjoint observations
            }
        });
    }

    // Where each frame's reflections sit in the key numbering, and how many of them survive. Building in
    // index order keeps each frame's observations contiguous and in the order they had, so the per-frame
    // ranges still describe them and every per-frame sum keeps its sequence of roundings.
    std::vector<int32_t> src_start(n_frames, 0);
    {
        int32_t at = 0;
        for (int o = 0; o < n_frames; ++o) {
            src_start[o] = at;
            at += static_cast<int32_t>(partials_out[o].reflections.size());
        }
    }
    frame_count.assign(n_frames, 0);
    ParallelFor(n_frames, nthreads, [&](int o) {
        int32_t c = 0;
        const int32_t n = static_cast<int32_t>(partials_out[o].reflections.size());
        for (int32_t j = 0; j < n; ++j) c += keep[src_start[o] + j];
        frame_count[o] = c;
    });
    frame_start.assign(n_frames, 0);
    int32_t n_keep = 0;
    for (int o = 0; o < n_frames; ++o) {
        frame_start[o] = n_keep;
        n_keep += frame_count[o];
    }

    // Where each surviving observation will land: the per-frame prefix over `keep`, taken on its own
    // before anything eighty bytes wide exists. The remap below is then free to consume `keys` - the
    // one other reader of these indices - so the key array is gone before the observation array is
    // built, instead of the two coexisting at another third of its size.
    std::unique_ptr<int32_t[]> new_idx(new int32_t[n_obs]);   // only written, and read, where keep[i]
    ParallelFor(n_frames, nthreads, [&](int o) {
        int32_t src = src_start[o];
        int32_t at = frame_start[o];
        const int32_t n = static_cast<int32_t>(partials_out[o].reflections.size());
        for (int32_t j = 0; j < n; ++j, ++src)
            if (keep[src]) new_idx[src] = at++;
    });

    // The surviving runs, in the same order, each owning the same sorted keys remapped to the
    // observation indices just assigned.
    int n_keep_run = 0;
    std::vector<int32_t> dst_run(n_run, -1), dst_start(n_run, 0);
    {
        int32_t at = 0;
        for (int r = 0; r < n_run; ++r)
            if (keep_run[r]) { dst_run[r] = n_keep_run++; dst_start[r] = at; at += rawrun_count[r]; }
    }
    perm.resize(n_keep);
    std::vector<int32_t> ns(n_keep_run), nc(n_keep_run), nh(n_keep_run), nk(n_keep_run), nl(n_keep_run);
    std::vector<float> nd(n_keep_run);
    ParallelChunks(n_run, nthreads, [&](int lo, int hi) {
        for (int r = lo; r < hi; ++r) {
            const int rr = dst_run[r];
            if (rr < 0) continue;
            const int32_t at = dst_start[r];
            ns[rr] = at; nc[rr] = rawrun_count[r];
            nh[rr] = rawrun_h[r]; nk[rr] = rawrun_k[r]; nl[rr] = rawrun_l[r]; nd[rr] = rawrun_d[r];
            for (int32_t p = 0; p < rawrun_count[r]; ++p)
                perm[at + p] = new_idx[keys[rawrun_start[r] + p].idx];
        }
    });
    rawrun_start.swap(ns); rawrun_count.swap(nc);
    rawrun_h.swap(nh); rawrun_k.swap(nk); rawrun_l.swap(nl); rawrun_d.swap(nd);
    keys.reset();   // consumed (see the header)
    // Everything above that only served the remap - the old runs now in ns..nd, the per-run maps and
    // new_idx - is handed back before the observation array below is built, not at the end of the
    // function: on a long axis it is a gigabyte beside the largest array of the ingest.
    for (auto *v : {&ns, &nc, &nh, &nk, &nl, &dst_run, &dst_start})
        std::vector<int32_t>().swap(*v);
    new_idx.reset();
    std::vector<float>().swap(nd);
    std::vector<uint8_t>().swap(keep_run);

    // The observations themselves, one frame per thread. finite_ok is the per-obs AcceptReflection
    // finiteness (immutable) - it lets ComputeAsuGroups stamp the ASU-group id per obs from a flat
    // 1-byte array instead of re-reading the fat Obs struct for every space group.
    //
    // delta_phi is re-solved against the smoothed geometry right here, and what the partiality
    // recompute reads besides it - zeta, and d where an energy bandwidth broadens the rocking curve -
    // is kept beside it, so the smoothing that follows (SmoothMosaicityAndPartiality) does not sweep
    // the source reflections again.
    finite_ok.assign(n_keep, 0);
    ingest_delta_phi.reset(new float[n_keep]);
    ingest_partiality.reset(new float[n_keep]);
    ingest_image_number.reset(new float[n_keep]);
    ingest_zeta.reset(new float[n_keep]);
    ingest_d.reset(new float[n_keep]);
    std::atomic<int64_t> n_resolved{0}, n_negative_var{0};
    partials.clear();
    partials.resize(n_keep);
    corr_ingested.resize(n_keep);
    ParallelFor(n_frames, nthreads, [&](int o) {
        int32_t src = src_start[o];
        int32_t at = frame_start[o];
        int64_t resolved = 0, negative_var = 0;
        for (const auto &r : partials_out[o].reflections) {
            if (!keep[src]) { ++src; continue; }
            ++src;
            PartialObs &obs = partials[at];
            obs.r = &r;
            // The whole deterministic correction - Lorentz x polarization x sensor efficiency x air path - is the
            // numerator of corr, so the two halves are multiplied back together here. The incident flux is
            // divided out at the same time so the fits below see only what is left; it is the one term in
            // the product that is measured from the data rather than computed from the geometry.
            obs.prescaling_corr = static_cast<float>(r.prescaling_corr * r.qe_corr * r.flight_corr / frame_flux[o]);
            obs.partiality = r.partiality;
            obs.frame = o;
            obs.corr = r.image_scale_corr;
            finite_ok[at] = (std::isfinite(r.I) && std::isfinite(obs.prescaling_corr) && obs.prescaling_corr != 0.0f
                             && std::isfinite(r.sigma) && r.sigma > 0.0f && !(r.var_bkg < 0.0f)) ? 1 : 0;
            negative_var += r.var_bkg < 0.0f;   // refused as in AcceptReflection
            ingest_delta_phi[at] = SmoothedDeltaPhi(sg, o, r.h, r.k, r.l, r.delta_phi_deg, resolved);
            ingest_partiality[at] = r.partiality;
            ingest_image_number[at] = r.image_number;
            ingest_zeta[at] = r.zeta;
            if (ingest_d) ingest_d[at] = r.d;
            corr_ingested[at] = r.image_scale_corr;
            ++at;
        }
        n_resolved += resolved;
        n_negative_var += negative_var;
    });

    n_partials_obs = n_keep;
    if (sg.half > 0)
        logger->Info("Smoothed per-frame geometry over +-{} frames (chosen by cross-validation); "
                     "recomputed delta_phi for {} of {} partials", sg.half, n_resolved.load(), n_keep);

    if (n_negative_var > 0)
        logger->Info("RotationScaleMerge: {} observations left out - their background variance is below zero",
                     n_negative_var.load());
    if (n_keep < n_obs)
        logger->Info("RotationScaleMerge: dropped {} of {} observations ({} of {} distinct hkl) outside the "
                    "requested resolution range - nothing downstream could have merged them",
                    n_obs - n_keep, n_obs, n_run - n_keep_run, n_run);
}

namespace {
    // Rotate v about a unit axis by angle (Rodrigues).
    Coord RotateAbout(const Coord &v, const Coord &axis, double angle) {
        const double c = std::cos(angle), s = std::sin(angle);
        return v * static_cast<float>(c) + (axis % v) * static_cast<float>(s)
               + axis * static_cast<float>((axis * v) * (1.0 - c));
    }

    // The rotation angle (rad) at which reciprocal vector p0 meets the Ewald sphere, in the frame's
    // own reference. Same solve as BraggPredictionRot, kept to the branch nearest phi_near so the
    // reflection keeps the rocking-curve position it was integrated at.
    std::optional<float> SolvePhi(const Coord &p0, const Coord &S0, const Coord &m1, const Coord &m2,
                                  const Coord &m3, float m2_S0, float m3_S0, float phi_near) {
        const float p0_sq = p0 * p0;
        if (!(p0_sq > 0.0f))
            return std::nullopt;
        const float p0_m1 = p0 * m1, p0_m2 = p0 * m2, p0_m3 = p0 * m3;
        const float rho_sq = p0_sq - p0_m2 * p0_m2;
        const float p_m3 = (-p0_sq / 2 - p0_m2 * m2_S0) / m3_S0;
        if (!(rho_sq > p_m3 * p_m3))
            return std::nullopt;
        const float root = std::sqrt(rho_sq - p_m3 * p_m3);

        std::optional<float> best;
        for (const float p_m1 : {root, -root}) {
            const float cosphi = (p_m1 * p0_m1 + p_m3 * p0_m3) / rho_sq;
            const float sinphi = (p_m1 * p0_m3 - p_m3 * p0_m1) / rho_sq;
            const float phi = -std::atan2(sinphi, cosphi);
            if (!best.has_value() || std::fabs(phi - phi_near) < std::fabs(*best - phi_near))
                best = phi;
        }
        return best;
    }
} // namespace

// Smooth the per-frame crystal orientation in frame order, for every partial's delta_phi to be
// recomputed from the smoothed lattice (SmoothedDeltaPhi).
//
// Geometry is re-refined independently on EVERY frame, against that frame's spots alone - as few as
// a dozen on a sparse crystal. Measured over ten datasets the per-frame orientation carries two
// components: a slow drift that is real (rugnux and XDS agree to R^2 0.83-0.88 on the two crystals
// that genuinely slip, by 1.5 and 0.54 deg), and a fast jitter that is fit noise, scaling with
// spots-per-frame at exponent -0.79 where counting noise alone would give -0.5. The jitter is worth
// 1-8% on merged intensities, 24% on the sparsest crystal.
//
// It cannot simply be refined less. Batteries: no per-image refinement at all loses six space groups
// and a whole crystal; dropping the beam-centre terms holds the space groups but is worse on 31 of
// 37 crystals. The freedom is earning its keep, so the fix is to keep it and suppress only the
// frequency band that cannot be physical - a crystal does not re-orient and snap back frame to frame.
//
// The window is capped: cross-validation scores how well the neighbours PREDICT a frame's
// orientation, which on a crystal that barely drifts keeps improving with width, but the per-frame
// fit is also absorbing a real per-frame systematic (dropping its beam-centre terms costs 31 of 37
// crystals), and smoothing too wide destroys that. The cap keeps the absorption local.
//
// The window is chosen per dataset by leave-one-out cross-validation rather than fixed, because the
// two components vary hugely between crystals (drift 0.018 to 1.288 deg, jitter 0.005 to 0.221): one
// window would over-smooth a fast-slipping crystal and under-smooth a sparse one. The frame's own
// value is excluded when scoring, so a window is only preferred if it PREDICTS that frame better,
// which is exactly the noise-versus-drift trade.
RotationScaleMerge::SmoothedGeometry RotationScaleMerge::SmoothedFrameGeometry() const {
    SmoothedGeometry sg;
    const auto gon = x.GetGoniometer();
    if (!gon || n_frames < 5)
        return sg;

    const Coord axis = gon->GetAxis().Normalize();
    const double increment_rad = gon->GetIncrement_deg() * PI / 180.0;
    if (!(std::fabs(increment_rad) > 0.0))
        return sg;

    // De-rotate each frame's lattice back to a common reference, so what is left is the crystal
    // orientation itself rather than the goniometer turning. Sign checked against the data: undoing
    // the turn drops the median frame-to-frame change of a lattice vector 0.170 -> 0.0066 A on a
    // well-conditioned crystal (a factor of 26); getting it backwards doubles it instead.
    std::vector<std::array<Coord, 3>> orient(n_frames);
    std::vector<uint8_t> have(n_frames, 0);
    for (int f = 0; f < n_frames; ++f) {
        const auto &l = partials_out[f].latt;
        const Coord v[3] = {l.Vec0(), l.Vec1(), l.Vec2()};
        if (!std::isfinite(v[0].x) || !std::isfinite(v[1].x) || !std::isfinite(v[2].x))
            continue;
        // A frame that never indexed keeps a default-constructed lattice, whose vectors are all zero
        // - finite, so the test above lets it through. Averaging that in pulls its neighbours'
        // orientation towards the origin, and scoring it makes the cross-validation below compare
        // windows on noise. Require a real cell.
        if (!(l.CalcVolume() > 0.0f))
            continue;
        for (int j = 0; j < 3; ++j)
            orient[f][j] = RotateAbout(v[j], axis, f * increment_rad);
        have[f] = 1;
    }

    auto window_mean = [&](int f, int half, bool exclude_self) -> std::optional<std::array<Coord, 3>> {
        std::array<Coord, 3> sum{Coord{0, 0, 0}, Coord{0, 0, 0}, Coord{0, 0, 0}};
        int n = 0;
        for (int g = std::max(0, f - half); g <= std::min(n_frames - 1, f + half); ++g) {
            if (!have[g] || (exclude_self && g == f))
                continue;
            for (int j = 0; j < 3; ++j)
                sum[j] = sum[j] + orient[g][j];
            ++n;
        }
        if (n == 0)
            return std::nullopt;
        for (int j = 0; j < 3; ++j)
            sum[j] = sum[j] * (1.0f / n);
        return sum;
    };

    // Pick the half-window that best predicts each frame's own orientation from its neighbours.
    int best_half = 0;
    double best_score = std::numeric_limits<double>::infinity();
    for (const int half : {1, 2, 4, 7, 12, 20}) {
        double score = 0.0;
        int n = 0;
        for (int f = 0; f < n_frames; ++f) {
            if (!have[f])
                continue;
            const auto pred = window_mean(f, half, true);
            if (!pred)
                continue;
            for (int j = 0; j < 3; ++j) {
                const Coord d = orient[f][j] - (*pred)[j];
                score += d * d;
            }
            ++n;
        }
        if (n > 0 && score / n < best_score) {
            best_score = score / n;
            best_half = half;
        }
    }
    if (best_half == 0)
        return sg;

    std::vector<std::array<Coord, 3>> smoothed(n_frames);
    std::vector<uint8_t> ok(n_frames, 0);
    for (int f = 0; f < n_frames; ++f) {
        if (!have[f])
            continue;
        if (const auto m = window_mean(f, best_half, false)) {
            for (int j = 0; j < 3; ++j)
                smoothed[f][j] = RotateAbout((*m)[j], axis, -f * increment_rad);
            ok[f] = 1;
        }
    }

    // delta_phi is recomputed from the smoothed lattice as each kept partial is built
    // (BuildInRangeObservations). Everything downstream - partiality, the 3D combine, the per-frame
    // scale - is rebuilt from it, and this runs before the GPU upload, so the device path picks it up
    // with no separate kernel.
    sg.half = best_half;
    sg.S0 = x.GetScatteringVector();
    sg.m2 = axis;
    sg.m1 = (sg.m2 % sg.S0).Normalize();
    sg.m3 = (sg.m1 % sg.m2).Normalize();
    sg.m2_S0 = sg.m2 * sg.S0;
    sg.m3_S0 = sg.m3 * sg.S0;

    // The reciprocal basis follows the frame's smoothed lattice, not the observation, so build it once
    // per frame. Each of Astar/Bstar/Cstar is a cross product and a cell volume, and there are tens of
    // millions of observations against a couple of thousand frames.
    sg.recip.resize(n_frames);
    sg.ok = std::move(ok);
    for (int f = 0; f < n_frames; ++f) {
        if (!sg.ok[f]) continue;
        const CrystalLattice sl(smoothed[f][0], smoothed[f][1], smoothed[f][2]);
        sg.recip[f] = {sl.Astar(), sl.Bstar(), sl.Cstar()};
    }
    return sg;
}

// The delta_phi of reflection r of frame o, re-solved against the frame's smoothed lattice where there
// is one (see SmoothedFrameGeometry), as integrated otherwise. Counts the re-solved ones in n.
float RotationScaleMerge::SmoothedDeltaPhi(const SmoothedGeometry &sg, int o, int32_t h, int32_t k, int32_t l,
                                           float delta_phi_deg, int64_t &n) {
    if (sg.ok.empty() || !sg.ok[o])
        return delta_phi_deg;
    const std::array<Coord, 3> &rc = sg.recip[o];
    const Coord p0 = rc[0] * static_cast<float>(h) + rc[1] * static_cast<float>(k)
                     + rc[2] * static_cast<float>(l);
    const float phi_near = delta_phi_deg * static_cast<float>(PI) / 180.0f;
    const auto phi = SolvePhi(p0, sg.S0, sg.m1, sg.m2, sg.m3, sg.m2_S0, sg.m3_S0, phi_near);
    if (!phi || !std::isfinite(*phi))
        return delta_phi_deg;
    ++n;
    return *phi * 180.0f / static_cast<float>(PI);
}

// Per-frame mosaicity to recompute partiality from (mos_smooth). A forced (fixed) mosaicity overrides
// every frame; otherwise use the per-frame value measured at integration (image-local, deterministic).
std::vector<float> RotationScaleMerge::SmoothedMosaicity() const {
    const auto forced_mosaicity = x.GetScalingSettings().GetForcedMosaicity();
    std::vector<double> mos_raw(n_frames, NAN);
    if (forced_mosaicity.has_value() && std::isfinite(*forced_mosaicity) && *forced_mosaicity > 0.0) {
        for (int o = 0; o < n_frames; ++o) mos_raw[o] = *forced_mosaicity;
    } else {
        for (int o = 0; o < n_frames; ++o) {
            const auto &m = partials_out[o].mosaicity_deg;
            if (m && std::isfinite(*m) && *m > 0.0f) mos_raw[o] = *m;
        }
    }

    // Frame-order moving average with the same window as smooth-G (a rotation range -> frame count).
    // With smoothing off, fall back to the per-frame value (still deterministic, just unsmoothed).
    const auto ss = x.GetScalingSettings();
    const double smooth_deg = ss.GetSmoothGDegrees();
    const auto gon = x.GetGoniometer();
    const double osc = gon ? std::fabs(gon->GetIncrement_deg()) : 0.0;
    std::vector<float> mos_smooth(n_frames, NAN);
    if (smooth_deg > 0.0 && osc > 1e-6) {
        int window = std::max(1, static_cast<int>(std::lround(smooth_deg / osc)));
        if (window % 2 == 0) ++window;
        const int half = window / 2;
        for (int o = 0; o < n_frames; ++o) {
            double sum = 0.0;
            int cnt = 0;
            for (int j = std::max(0, o - half); j <= std::min(n_frames - 1, o + half); ++j)
                if (std::isfinite(mos_raw[j])) { sum += mos_raw[j]; ++cnt; }
            if (cnt > 0) mos_smooth[o] = static_cast<float>(sum / cnt);
        }
    } else {
        for (int o = 0; o < n_frames; ++o) mos_smooth[o] = static_cast<float>(mos_raw[o]);
    }

    // A frame too sparse to fit its own rocking width still records reflections, and on a weakly
    // diffracting crystal most frames are that sparse - so the smoothing window can be empty over long
    // stretches. Those frames used to fall back on the fixed default, a width that has nothing to do
    // with this crystal; the run's own median is the same measurement its neighbours made.
    std::vector<double> measured;
    for (int o = 0; o < n_frames; ++o)
        if (std::isfinite(mos_smooth[o])) measured.push_back(mos_smooth[o]);
    if (!measured.empty()) {
        std::nth_element(measured.begin(), measured.begin() + measured.size() / 2, measured.end());
        const auto median = static_cast<float>(measured[measured.size() / 2]);
        for (int o = 0; o < n_frames; ++o)
            if (!std::isfinite(mos_smooth[o])) mos_smooth[o] = median;
    }
    return mos_smooth;
}

// The widths against resolution (RockingWidthFit.h), measured on these partials and carried as hypotheses
// (UseRockingWidth), where the engine is to carry them. A forced mosaicity is the whole width by request.
// The fit reads only the outcomes and the smoothed mosaicity, so it runs from the host half of the ingest on,
// beside the rest of it, and SmoothMosaicity takes its answer.
void RotationScaleMerge::StartRockingWidthFit() {
    const auto forced_mosaicity = x.GetScalingSettings().GetForcedMosaicity();
    const auto gon = x.GetGoniometer();
    rocking_width_fit = {};
    if (rocking_width_hypotheses && segments.empty()
        && !(forced_mosaicity.has_value() && std::isfinite(*forced_mosaicity) && *forced_mosaicity > 0.0) && gon)
        rocking_width_fit = std::async(std::launch::async, [&frames = partials_out, mos = SmoothedMosaicity(),
                                                            wedge = std::fabs(gon->GetWedge_deg()),
                                                            increment = gon->GetIncrement_deg(),
                                                            gap = max_frame_gap,
                                                            bandwidth = x.GetBandwidthFWHM().value_or(0.0f) / 2.3548,
                                                            wavelength = x.GetWavelength_A(), n = nthreads] {
            return FitRockingWidth(frames, mos, wedge, increment, gap, bandwidth, wavelength, n);
        });
}

void RotationScaleMerge::SmoothMosaicity() {
    mos_smooth = SmoothedMosaicity();
    rocking_width = RockingWidthFit{};
    rocking_partiality.reset();
    corr_single_width.reset();
    rocking_width_in_use = 0;
    if (rocking_width_fit.valid()) {
        rocking_width = rocking_width_fit.get();
        rocking_width_fit = {};
        const RockingWidthFit &w = rocking_width;
        if (w.n_events > 0)
            logger->Info("Rocking width, on {} events ({} partials): sigma^2 = sigma_M^2 + ({:.2e} 1/A x d)^2 at "
                         "{:.4f} of the single width's residual, ({:.3f} sigma_M)^2 + ({:.2e} 1/A x d)^2 at {:.4f} - "
                         "carried as hypotheses beside the single width", w.n_events, w.n_partials,
                         w.rho.rlp_sigma_recipA, w.single.rss > 0.0 ? w.rho.rss / w.single.rss : 1.0,
                         w.kappa_rho.kappa, w.kappa_rho.rlp_sigma_recipA,
                         w.single.rss > 0.0 ? w.kappa_rho.rss / w.single.rss : 1.0);
    }
}

std::vector<RockingWidthModel> RotationScaleMerge::RockingWidths() const {
    if (!rocking_partiality)
        return {rocking_width.single};
    return {rocking_width.single, rocking_width.rho, rocking_width.kappa_rho};
}

void RotationScaleMerge::UseRockingWidth(int w) {
    if (w == rocking_width_in_use)
        return;
    const std::vector<float> &single = (*rocking_partiality)[0];
    const std::vector<float> &to = (*rocking_partiality)[w];
    const int n = static_cast<int>(to.size());
    // corr carries 1 / partiality (see SmoothMosaicityAndPartiality). Made from the single width's corr every
    // time, not from the width in use, so a width's merges divide by the same numbers whatever widths came before.
    ParallelChunks(n, ThreadsForWork(n, nthreads), [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i)
            corr_ingested[i] = single[i] > 0.0f && to[i] > 0.0f ? (*corr_single_width)[i] * (single[i] / to[i])
                                                                : (*corr_single_width)[i];
    });
    ParallelChunks(static_cast<int>(partials.size()), ThreadsForWork(partials.size(), nthreads), [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i)
            partials[i].partiality = to[i];
    });
#ifdef JFJOCH_USE_CUDA
    if (gpu_active_)
        gpu_->SetObsField(RotationScaleMergeGPU::ObsField::Partiality, 0, n, to.data());
#endif
    partial_loop_memos.clear();   // each holds the corr of every partial
    rocking_width_in_use = w;
    const RockingWidthModel m = RockingWidths()[w];
    logger->Info("Rocking width: the merges from here on divide by sigma^2 = ({:.3f} sigma_M)^2 + ({:.2e} 1/A x d)^2",
                 m.kappa, m.rlp_sigma_recipA);
}

void RotationScaleMerge::SmoothMosaicityAndPartiality() {
    // One rocking event, one exact-Bragg angle. Every partial's delta_phi is solved from its OWN
    // frame's lattice - by the predictor, and again against the smoothed geometry (SmoothedDeltaPhi) -
    // so the per-frame orientation jitter enters each frame of an event independently and the frames
    // stop sitting exactly one oscillation apart on the rocking curve.
    // Their partialities then no longer tile it, and the error grows with the number of frames the
    // event spans - which is 1/zeta - so it appears as a zeta-graded systematic that nothing in the
    // integrator can reach. For the frames of ONE event the geometry is exact: each frame has already
    // turned one oscillation further, so delta_phi(f) is linear in f with slope MINUS the increment.
    // Sign checked against the data rather than derived - the measured mean frame-to-frame slope is
    // -0.19996 deg/frame at an increment of 0.20000. So fit the only free number, the offset,
    // averaging the jitter over the event, and lay the partials back on that line. Measured rms
    // departure from it: 0.25 deg, larger than the oscillation itself, because a small orientation
    // wobble is amplified by 1/zeta.
    const auto gon_ev = x.GetGoniometer();
    const double increment_deg = gon_ev ? gon_ev->GetIncrement_deg() : 0.0;
    if (std::fabs(increment_deg) > 0.0) {
        std::atomic<int64_t> n_events{0}, n_partials{0};
        ParallelChunks(static_cast<int>(rawrun_start.size()), nthreads, [&](int lo_r, int hi_r) {
            int64_t l_ev = 0, l_pa = 0;
            for (int r = lo_r; r < hi_r; ++r) {
                const int lo = rawrun_start[r], hi = lo + rawrun_count[r];
                int i = lo;
                while (i < hi) {
                    int j = i + 1;
                    while (j < hi && ingest_image_number[perm[j]]
                                     - ingest_image_number[perm[j - 1]] <= max_frame_gap)
                        ++j;
                    if (j - i >= 2) {
                        const float f0 = ingest_image_number[perm[i]];
                        double sum = 0.0;
                        int n = 0;
                        for (int m = i; m < j; ++m) {
                            const int p = perm[m];
                            if (!std::isfinite(ingest_delta_phi[p])) continue;
                            sum += ingest_delta_phi[p] + increment_deg * (ingest_image_number[p] - f0);
                            ++n;
                        }
                        if (n >= 2) {
                            const double c = sum / n;
                            for (int m = i; m < j; ++m) {
                                const int p = perm[m];
                                ingest_delta_phi[p] = static_cast<float>(c - increment_deg
                                                                        * (ingest_image_number[p] - f0));
                            }
                            ++l_ev;
                            l_pa += j - i;
                        }
                    }
                    i = j;
                }
            }
            n_events += l_ev;
            n_partials += l_pa;
        });
        logger->Info("One exact-Bragg angle per rocking event: {} events, {} partials relaid",
                    n_events.load(), n_partials.load());
    }

    SmoothMosaicity();
    const auto gon = x.GetGoniometer();
    // Recompute each partial's partiality from the smoothed mosaicity (same wedge the predictor used).
    // Frames without a mosaicity keep the stored partiality.
    const double wedge = gon ? std::fabs(gon->GetWedge_deg()) : 0.0;
    // Energy bandwidth broadens each reflection's rocking curve by (dlambda/lambda)*tan(theta_B) on top
    // of the mosaicity - the same term the predictor adds and the mosaicity fit takes out, so the
    // partiality recomputed here matches the one integration was based on. sin(theta_B) = lambda/(2d).
    const double bandwidth_sigma = x.GetBandwidthFWHM().value_or(0.0f) / 2.3548;
    const double half_wavelength_A = x.GetWavelength_A() / 2.0;
    // The widths carried beside the single one (UseRockingWidth): each partial's partiality under each.
    const std::vector<RockingWidthModel> widths = rocking_width.n_events > 0
            ? std::vector<RockingWidthModel>{rocking_width.single, rocking_width.rho, rocking_width.kappa_rho}
            : std::vector<RockingWidthModel>{};
    if (!widths.empty())
        rocking_partiality = std::make_shared<std::vector<std::vector<float>>>(
                widths.size(), std::vector<float>(corr_ingested.size()));
    ParallelFor(n_frames, nthreads, [&](int f) {
        for (int i = frame_start[f]; i < frame_start[f] + frame_count[f]; ++i) {
            const float zeta = ingest_zeta[i];
            const float p_old = ingest_partiality[i];
            for (size_t w = 1; w < widths.size(); ++w) {
                const float mos = ingest_d[i] > 0.0f
                        ? static_cast<float>(RockingWidth_deg(widths[w], mos_smooth[f], ingest_d[i], bandwidth_sigma,
                                                              2.0 * half_wavelength_A))
                        : NAN;
                (*rocking_partiality)[w][i] = std::isfinite(mos) && mos > 1e-6f && std::isfinite(zeta) && zeta > 0.0f
                                              && std::isfinite(ingest_delta_phi[i])
                                              ? RotationPartiality(ingest_delta_phi[i], zeta, mos, wedge) : p_old;
            }
            float mos = mos_smooth[f];
            if (bandwidth_sigma > 0.0 && ingest_d[i] > 0.0f) {   // ingest_d is kept exactly then
                const double sin_theta = half_wavelength_A / ingest_d[i];
                const double sigma_bw = (180.0 / PI) * bandwidth_sigma * sin_theta
                                        / std::sqrt(1.0 - sin_theta * sin_theta);
                mos = static_cast<float>(std::sqrt(mos * mos + sigma_bw * sigma_bw));
            }
            if (!(std::isfinite(mos) && mos > 1e-6f && std::isfinite(zeta) && zeta > 0.0f
                  && std::isfinite(ingest_delta_phi[i]))) {
                if (!widths.empty()) (*rocking_partiality)[0][i] = p_old;
                continue;
            }
            // corr carries 1 / partiality - the predictor's, which image_scale_corr was formed with -
            // and it has to be the partiality everything downstream uses: the recomputed one. Where
            // the partials are scaled, every fitted frame's corr is rebuilt from it anyway; where they
            // are not (too few rocking events per frame, small molecules), corr is what the combine
            // divides each partial by, and with the predictor's per-frame partiality left in it the
            // parts of one rocking curve no longer add up to the reflection: measured on a 0.2 deg
            // small-molecule sweep, the combined fulls scattered 13% rms about the plain sum of the
            // same partials, and ISa was 10 where it is 31 with the recomputed partiality.
            const float p_new = RotationPartiality(ingest_delta_phi[i], zeta, mos, wedge);
            if (p_old > 0.0f && p_new > 0.0f)
                corr_ingested[i] *= p_old / p_new;
            ingest_partiality[i] = p_new;
            if (!widths.empty()) (*rocking_partiality)[0][i] = p_new;
        }
    });
    if (rocking_partiality)
        corr_single_width = std::make_shared<const std::vector<float>>(corr_ingested);
    ingest_zeta.reset();
    ingest_d.reset();
    logger->Info("Recomputed partiality from frame-order-smoothed mosaicity");
}

int RotationScaleMerge::ComputeAsuGroups(const HKLKeyGenerator &keygen) {
    // One ASU reduction per distinct raw hkl (not per observation): a raw hkl is eligible if it is not
    // systematically absent and its resolution is in range. Group the eligible raw hkls by ASU key
    // (sort the ~#distinct-hkl keys, not the millions of observations), then hand out dense ids.
    const int n_run = static_cast<int>(rawrun_start.size());
    std::vector<uint64_t> key(n_run);
    std::vector<uint8_t> eligible(n_run, 0);
    // The gemmi ASU reduction / absence test per raw hkl is the cost here and is independent per run
    // (HKLKeyGenerator is const, so concurrent reads are safe) - compute keys in parallel chunks.
    ParallelChunks(n_run, nthreads, [&](int lo, int hi) {
        for (int r = lo; r < hi; ++r) {
            rawrun_group[r] = -1;
            if (keygen.IsSystematicallyAbsent(rawrun_h[r], rawrun_k[r], rawrun_l[r]))
                continue;
            const float d = rawrun_d[r];   // resolution is a per-raw-hkl property (all its partials share d)
            if (!std::isfinite(d) || d <= 0.0f) continue;
            if (d_min_limit && d < *d_min_limit) continue;
            key[r] = keygen(rawrun_h[r], rawrun_k[r], rawrun_l[r]).pack();
            eligible[r] = 1;
        }
    });
    // The key travels with the run it belongs to, so the sort and the run-detection below read the
    // key they are standing on instead of chasing it back through `key`. Which of two runs with the
    // SAME key ends up first cannot matter: the packed key holds h, k, l and the hand exactly, so every
    // run in a tie reduces to the same ASU reflection - and it is the one the packed key unpacks to,
    // which is where the representative below is read from. The tie is still broken on the run, so
    // the order is a total one and the sort can go on all threads (ParallelSort).
    struct RunKey { uint64_t key; int32_t run; };
    std::vector<RunKey> sorted;
    sorted.reserve(n_run);
    for (int r = 0; r < n_run; ++r)
        if (eligible[r]) sorted.push_back({key[r], r});
    ParallelSort(sorted.begin(), sorted.end(), nthreads, [](const RunKey &a, const RunKey &b) {
        return a.key < b.key || (a.key == b.key && a.run < b.run);
    });

    // Where a group starts is a property of the sorted keys alone, so mark the starts on all threads and
    // number them with a prefix - the same ids the append-as-you-go walk handed out.
    const int ns = static_cast<int>(sorted.size());
    std::vector<int32_t> gid(ns);
    ParallelChunks(ns, ThreadsForWork(sorted.size(), nthreads), [&](int lo, int hi) {
        for (int j = lo; j < hi; ++j)
            gid[j] = (j == 0 || sorted[j].key != sorted[j - 1].key) ? 1 : 0;
    });
    int n_groups = 0;
    for (int j = 0; j < ns; ++j) { n_groups += gid[j]; gid[j] = n_groups - 1; }
    group_h.assign(n_groups, 0); group_k.assign(n_groups, 0); group_l.assign(n_groups, 0);
    ParallelChunks(ns, ThreadsForWork(sorted.size(), nthreads), [&](int lo, int hi) {
        for (int j = lo; j < hi; ++j) {
            const int r = sorted[j].run;
            rawrun_group[r] = gid[j];
            if (j > 0 && gid[j] == gid[j - 1]) continue;
            const HKLKey hkl = HKLKey::unpack(sorted[j].key);   // what keygen returned for this run
            group_h[gid[j]] = hkl.plus ? hkl.h : -hkl.h;
            group_k[gid[j]] = hkl.plus ? hkl.k : -hkl.k;
            group_l[gid[j]] = hkl.plus ? hkl.l : -hkl.l;
        }
    });

#ifdef JFJOCH_USE_CUDA
    // With the GPU resident the per-observation ids and the group-ordered permutation are wanted on the
    // device only, which holds the raw-hkl runs and the observations already: hand it the runs in
    // group order and let it stamp, count and fill there, instead of building two observation-length
    // arrays here and uploading them.
    if (gpu_active_) {
        std::vector<int32_t> sorted_run(ns), gfirst(n_groups + 1);
        ParallelChunks(ns, ThreadsForWork(sorted.size(), nthreads), [&](int lo, int hi) {
            for (int j = lo; j < hi; ++j) {
                sorted_run[j] = sorted[j].run;
                if (j == 0 || gid[j] != gid[j - 1]) gfirst[gid[j]] = j;
            }
        });
        gfirst[n_groups] = ns;
        gpu_->BuildGroups(n_groups, rawrun_group.data(), ns, sorted_run.data(), gfirst.data());
        return n_groups;
    }
#endif
    // Without the GPU: stamp the ASU-group id per obs from its raw hkl + the precomputed finiteness, in
    // the flat array the CPU passes read it from (partial_group) and the group CSR below is counted from.
    // Plain arrays, here and for gperm below: every element is written, and a sized vector would
    // first zero all of them on one thread - once per merge, a sweep's worth of observations.
    partial_group.reset(new int32_t[n_partials_obs]);
    int32_t *group_ids = partial_group.get();
    // Parallel over raw-hkl runs: distinct runs own disjoint perm ranges, hence disjoint observations.
    ParallelChunks(n_run, nthreads, [&](int rlo, int rhi) {
        for (int r = rlo; r < rhi; ++r) {
            const int g = rawrun_group[r];
            const int lo = rawrun_start[r], hi = rawrun_start[r] + rawrun_count[r];
            for (int p = lo; p < hi; ++p) {
                const int i = perm[p];
                group_ids[i] = (g >= 0 && finite_ok[i]) ? g : -1;
            }
        }
    });

    // Group-ordered permutation (obs bucketed by ASU group, obs-index order) + its CSR, so the group
    // reduction is a deterministic segmented reduction (fixed order, no atomics) - on the GPU, and on the
    // CPU where it lets the groups be summed on all threads. A stable counting sort by group, parallel via
    // per-chunk histograms over the flat group_ids; bit-identical to a serial fill (chunk order ==
    // obs-index order, each chunk fills its groups sequentially).
    {
        const int n = n_partials_obs;
        const int nt = static_cast<int>(std::max<size_t>(1, std::min(nthreads, static_cast<size_t>(std::max(1, n)))));
        const int chunk = (n + nt - 1) / nt;
        const int n_hist = chunk > 0 ? (n + chunk - 1) / chunk : 0;   // chunks with work in them; <= nt
        // One flat buffer of n_hist rows, deliberately left uninitialised: a chunk zeroes its own row on
        // its own thread, immediately before counting into it. As a vector of vectors this was a quarter
        // of a gigabyte value-initialised on ONE thread before any counting started (n_groups runs into
        // the millions on a P1 pass), and it cost more than the counting did.
        const std::unique_ptr<int32_t[]> hist(new int32_t[static_cast<size_t>(n_hist) * n_groups]);
        const auto row = [&](int t) { return hist.get() + static_cast<size_t>(t) * n_groups; };

        // Pass 1 (parallel): per-chunk group histogram over the flat group_ids.
        std::vector<std::future<void>> f1;
        for (int t = 0; t < n_hist; ++t) {
            const int lo = t * chunk, hi = std::min(n, lo + chunk);
            f1.emplace_back(std::async(std::launch::async, [&, t, lo, hi] {
                RestoreThreadAffinity();   // not the engine's node (see IngestHost)
                int32_t *h = row(t);
                std::fill(h, h + n_groups, 0);
                for (int i = lo; i < hi; ++i) { const int g = group_ids[i]; if (g >= 0) ++h[g]; }
            }));
        }
        for (auto &f : f1) f.get();

        // CSR starts + convert hist[t][g] into chunk t's write base for group g (exclusive prefix over t).
        // Only the prefix ACROSS groups is sequential; the sum over the chunks inside one group, and
        // handing that group's chunks their bases, are per-group and go on all threads. The single loop
        // this replaces walked nt separate histograms one column at a time on one thread, which is nt
        // cache misses per group. Same sums in the same order, so the same numbers.
        std::vector<int32_t> gstart(n_groups), gcount(n_groups);
        const size_t hist_work = static_cast<size_t>(n_groups) * static_cast<size_t>(n_hist);
        ParallelChunks(n_groups, ThreadsForWork(hist_work, nthreads), [&](int glo, int ghi) {
            for (int g = glo; g < ghi; ++g) {
                int c = 0;
                for (int t = 0; t < n_hist; ++t) c += row(t)[g];
                gcount[g] = c;
            }
        });
        int acc = 0;
        for (int g = 0; g < n_groups; ++g) { gstart[g] = acc; acc += gcount[g]; }
        ParallelChunks(n_groups, ThreadsForWork(hist_work, nthreads), [&](int glo, int ghi) {
            for (int g = glo; g < ghi; ++g) {
                int base = gstart[g];
                for (int t = 0; t < n_hist; ++t) { int32_t &h = row(t)[g]; const int c = h; h = base; base += c; }
            }
        });

        // Pass 2 (parallel): each chunk fills its obs into gperm at its per-group base (stable). The
        // bases are advanced in the chunk's own row, which nothing else reads from here on - it used to
        // take a private copy of the whole row, which is the same quarter of a gigabyte again.
        std::unique_ptr<int32_t[]> gperm(new int32_t[acc]);
        std::vector<std::future<void>> f2;
        for (int t = 0; t < n_hist; ++t) {
            const int lo = t * chunk, hi = std::min(n, lo + chunk);
            f2.emplace_back(std::async(std::launch::async, [&, t, lo, hi] {
                RestoreThreadAffinity();   // not the engine's node (see IngestHost)
                int32_t *fill = row(t);
                for (int i = lo; i < hi; ++i) { const int g = group_ids[i]; if (g >= 0) gperm[fill[g]++] = i; }
            }));
        }
        for (auto &f : f2) f.get();
        partial_group_start = std::move(gstart);
        partial_group_count = std::move(gcount);
        partial_group_perm = std::move(gperm);
    }
    return n_groups;
}

void RotationScaleMerge::ReducePartialGroupMeans(int n_groups, std::vector<double> &out_mean) const {
    out_mean.assign(n_groups, NAN);
    ParallelChunks(n_groups, ThreadsForWork(partials.size(), nthreads), [&](int glo, int ghi) {
        for (int g = glo; g < ghi; ++g) {
            double sw = 0.0, swI = 0.0;
            const int lo = partial_group_start[g], hi = lo + partial_group_count[g];
            for (int p = lo; p < hi; ++p) {
                float I_corr = 0.0f;
                const PartialObs &o = partials[partial_group_perm[p]];
                const double w = ReferenceWeight(g, o.corr, o.partiality, o.r->I, o.r->sigma, min_partiality, I_corr);
                if (w <= 0.0) continue;
                sw += w;
                swI += w * I_corr;
            }
            if (sw > 0.0) out_mean[g] = swI / sw;
        }
    });
}

void RotationScaleMerge::ReduceScalingGroupMeans(int n_groups, const int32_t *group_start,
                                                 const int32_t *group_count, const FillVector<ScalingRef> &refs,
                                                 FillVector<float> &corr,
                                                 std::vector<double> &out_mean, const CorrUpdate *update) const {
    out_mean.resize(n_groups);
    ParallelChunks(n_groups, ThreadsForWork(corr.size(), nthreads), [&](int glo, int ghi) {
        for (int g = glo; g < ghi; ++g) {
            double sw = 0.0, swI = 0.0;
            const int lo = group_start[g], hi = lo + group_count[g];
            for (int p = lo; p < hi; ++p) {
                const ScalingRef &r = refs[p];
                if (update) update->Apply(r, corr[p]);
                float I_corr = 0.0f;
                const double w = ReferenceWeight(g, corr[p], r.partiality, r.I, r.sigma, min_partiality, I_corr);
                if (w <= 0.0) continue;
                sw += w;
                swI += w * I_corr;
            }
            out_mean[g] = sw > 0.0 ? swI / sw : NAN;
        }
    });
}

std::vector<double> RotationScaleMerge::SmoothLogScale(const std::vector<double> &y, const std::vector<double> &J,
                                                       double lambda) {
    // Following Eilers (2003) Anal. Chem. 75, 3631-3636 (Whittaker's smoother).
    // The normal equations (diag(J) + lambda D2'D2) x = J y, D2 the second-difference operator: a
    // symmetric band of half-width two, solved by its Cholesky factor in one pass down and one up.
    // A curve with no second difference (a straight line in log scale) costs nothing, so two frames
    // with information are enough to make the system definite - but only with a curve at all: without
    // one (lambda 0, a sweep too short for ChooseLogScaleSmoothing to choose one) a frame with no
    // information has nothing to take its scale from and its row of the system is zero, so each frame
    // keeps its own estimate. Solved, that row's zero pivot made every scale of the sweep NaN.
    //
    // Before the first frame with information and after the last there is nothing to bend the curve, and it
    // holds its value there: it is solved from the first such frame to the last only. Solved over them too,
    // it went on straight, and over the dark end of a sweep whose shutter stayed open - 9950 frames - the line
    // left the range of a double (log G -3050 after eight rounds): those frames' scales came back zero, their
    // log -inf in the next round, and that, at no information, made every scale of the sweep NaN.
    const int n_all = static_cast<int>(y.size());
    if (!(lambda > 0.0) || std::count_if(J.begin(), J.end(), [](double j) { return j > 0.0; }) < 2)
        return y;
    int first = 0, last = n_all - 1;
    while (!(J[first] > 0.0)) ++first;
    while (!(J[last] > 0.0)) --last;
    const int n = last - first + 1;
    const std::vector<double> J_in(J.begin() + first, J.begin() + last + 1);
    std::vector<double> a0(J_in), a1(n, 0.0), a2(n, 0.0);   // diagonal, first and second off-diagonal
    for (int i = 0; i + 2 < n; ++i) {
        a0[i] += lambda;       a0[i + 1] += 4.0 * lambda; a0[i + 2] += lambda;
        a1[i] -= 2.0 * lambda; a1[i + 1] -= 2.0 * lambda;
        a2[i] += lambda;
    }
    std::vector<double> l0(n), l1(n, 0.0), l2(n, 0.0), z(n), x(n);
    for (int j = 0; j < n; ++j) {
        const double p1 = j >= 1 ? l1[j - 1] : 0.0, p2 = j >= 2 ? l2[j - 2] : 0.0;
        l0[j] = std::sqrt(a0[j] - p1 * p1 - p2 * p2);
        if (j + 1 < n) l1[j] = (a1[j] - (j >= 1 ? l2[j - 1] * l1[j - 1] : 0.0)) / l0[j];
        if (j + 2 < n) l2[j] = a2[j] / l0[j];
    }
    for (int j = 0; j < n; ++j)
        z[j] = (J_in[j] * y[first + j] - (j >= 1 ? l1[j - 1] * z[j - 1] : 0.0)
                - (j >= 2 ? l2[j - 2] * z[j - 2] : 0.0)) / l0[j];
    for (int j = n - 1; j >= 0; --j)
        x[j] = (z[j] - (j + 1 < n ? l1[j] * x[j + 1] : 0.0) - (j + 2 < n ? l2[j] * x[j + 2] : 0.0)) / l0[j];
    std::vector<double> out(n_all);
    for (int f = 0; f < n_all; ++f)
        out[f] = x[std::clamp(f - first, 0, n - 1)];
    return out;
}

double RotationScaleMerge::ChooseLogScaleSmoothing(const std::vector<double> &y, const std::vector<double> &J,
                                                   int block, size_t nthreads,
                                                   const std::vector<std::pair<int, int>> &ranges_in) {
    // Blocks of `block` frames are left out in turn, every fifth block, and predicted from the curve
    // through the others; the lambda whose curve predicts them best (each frame at its own
    // information) is the one the data ask for. The grid runs in half decades from a curve that
    // follows every frame (lambda = J/100: a frame's neighbours barely pull on it) to one that is
    // straight over hundreds of frames.
    const int n = static_cast<int>(y.size());
    const std::vector<std::pair<int, int>> ranges = ranges_in.empty() ? std::vector<std::pair<int, int>>{{0, n}}
                                                                      : ranges_in;
    std::vector<uint8_t> in_range(n, 0);
    for (const auto &[first, count] : ranges)
        std::fill(in_range.begin() + first, in_range.begin() + first + count, 1);
    std::vector<double> positive;
    for (int f = 0; f < n; ++f)
        if (in_range[f] && J[f] > 0.0) positive.push_back(J[f]);
    if (positive.size() < 2 * CV_FOLDS)
        return 0.0;
    auto fold_of = [&](int f) { return (f / block) % CV_FOLDS; };
    const double j_typ = median_of(positive);
    constexpr int K_LO = -4, K_HI = 20;
    auto lambda_of = [&](int k) { return j_typ * std::pow(10.0, 0.5 * k); };
    // Every (lambda, fold) curve is its own solve, so they are made side by side, and the held-out
    // error is then added up exactly as a serial walk over the lambdas and folds adds it.
    const int n_solve = (K_HI - K_LO + 1) * CV_FOLDS;
    std::vector<std::vector<double>> curve(n_solve);
    ParallelFor(n_solve, nthreads, [&](int t) {
        const int fold = t % CV_FOLDS;
        std::vector<double> J_train(J);
        for (int f = 0; f < n; ++f)
            if (fold_of(f) == fold) J_train[f] = 0.0;
        curve[t] = y;
        for (const auto &[first, count] : ranges) {
            const std::vector<double> ys(y.begin() + first, y.begin() + first + count);
            const std::vector<double> Js(J_train.begin() + first, J_train.begin() + first + count);
            const std::vector<double> xs = SmoothLogScale(ys, Js, lambda_of(K_LO + t / CV_FOLDS));
            std::copy(xs.begin(), xs.end(), curve[t].begin() + first);
        }
    });
    double best_lambda = 0.0, best_err = INFINITY;
    for (int k = K_LO; k <= K_HI; ++k) {
        const double lambda = lambda_of(k);
        double err = 0.0;
        for (int fold = 0; fold < CV_FOLDS; ++fold) {
            const std::vector<double> &x = curve[(k - K_LO) * CV_FOLDS + fold];
            for (int f = 0; f < n; ++f)
                if (in_range[f] && fold_of(f) == fold) err += J[f] * (x[f] - y[f]) * (x[f] - y[f]);
        }
        if (err < best_err) {
            best_err = err;
            best_lambda = lambda;
        }
    }
    return best_lambda;
}

void RotationScaleMerge::FitScalingFrames(const FillVector<ScalingFit> &fit, const std::vector<int32_t> &fit_start,
                                          size_t min_obs, const std::vector<double> &group_mean_in,
                                          std::vector<double> &g) {
    const int n_fr = static_cast<int>(fit_start.size()) - 1;
    const int n_fit = static_cast<int>(fit.size());
    constexpr int FIT_PREFETCH = 16;
    std::vector<uint8_t> scaled(n_fr, 0);
    std::vector<double> info(n_fr, 0.0);
    ParallelFor(n_fr, nthreads, [&](int f) {
        double num = 0.0, den = 0.0;
        size_t n = 0;
        for (int i = fit_start[f]; i < fit_start[f + 1]; ++i) {
            // The group mean is a gather from an array as long as the group count - the cost of this
            // loop on a P1 merge - so it is asked for FIT_PREFETCH observations ahead.
            if (i + FIT_PREFETCH < n_fit) Prefetch(&group_mean_in[fit[i + FIT_PREFETCH].group]);
            const ScalingFit &o = fit[i];
            // The reference is the group's mean WITH this observation in it. Without it the update is
            // an undamped Jacobi step on the sparse graph a P1 merge of a short sweep is, and it
            // oscillates (measured: the gauge alternating 0.56 and 1.39 every other iteration on the
            // fulls of a 90 deg sweep). With it, a reflection measured once pulls its frame's G to the
            // value it already has and one measured twice half-way there, which is what damps the
            // step - the price is that a poorly connected merge creeps to its answer over tens of
            // iterations, which is what RunScalingLoop's tolerance is for.
            const double mean = group_mean_in[o.group];
            if (!std::isfinite(mean)) continue;
            const double weight = SafeInv(o.sigma, 1.0), w2 = weight * weight;
            const double coeff_per_mean = o.partiality * SafeInv(o.prescaling_corr, 1.0);
            const double coeff = coeff_per_mean * mean;
            num += w2 * coeff * static_cast<double>(o.I);
            den += w2 * coeff * coeff;
            ++n;
        }
        if (n < min_obs) return;
        g[f] = ScaleFromSums(num, den, info[f]);
        scaled[f] = 1;
    });
    frame_scaled_scratch = std::move(scaled);
    frame_info_scratch = std::move(info);
}

void RotationScaleMerge::ShrinkToRestrained(const char *what, const std::vector<double> &g_restrained,
                                            const std::vector<uint8_t> &fitted,
                                            const std::vector<int32_t> &frame_obs_count,
                                            std::vector<double> &g) const {
    // g comes in as a free fit and goes out shrunk toward g_restrained. d is what a frame's own
    // observations say about its scale beyond its neighbourhood's, and it is two things added: the
    // per-frame systematic the smoothing window averaged away, and the noise of the frame's own fit.
    //
    // They separate without a constant to choose, because the first is shared with the next frame
    // and the second is not: a rocking event spans several frames, so whatever moved this frame's
    // scale moved its neighbour's, while the fit's noise comes from disjoint observations. The
    // lag-1 covariance of d is therefore the systematic's variance and what is left of var(d) is
    // the fit's, and each frame keeps the fraction of its d that its own observations support -
    // everything on a merge that measures the scale to a fraction of a percent, nothing on one
    // where d is the fit talking to itself.
    //
    // Measured: on a 360 deg, 14x lysozyme merge the fulls' d is 2.2% rms with a lag-1
    // autocorrelation of 0.44, and keeping it is worth ISa 23.8 -> 27.0; on a 1440 deg sweep sliced
    // at a twentieth of its rocking curve, where a frame holds 25 fulls, d is 7.0% rms with a lag-1
    // autocorrelation of 0.02 and is discarded. Neither sweep was told which it was.
    const int n = static_cast<int>(g.size());
    std::vector<double> d(n, 0.0);
    std::vector<double> d2, cross, inv_n;
    auto usable = [&](int f) {
        return fitted[f] && frame_obs_count[f] > 0 && g_restrained[f] > 0.0
               && std::isfinite(g[f]) && g[f] > 0.0;
    };
    for (int f = 0; f < n; ++f)
        if (usable(f)) d[f] = std::log(g[f] / g_restrained[f]);
    for (int f = 0; f < n; ++f) {
        if (!usable(f)) continue;
        d2.push_back(d[f] * d[f]);
        inv_n.push_back(1.0 / frame_obs_count[f]);
        if (f + 1 < n && usable(f + 1)) cross.push_back(d[f] * d[f + 1]);
    }
    // Too few frames to read either variance off: leave the restrained scale where it is.
    if (d2.size() < MIN_FRAMES_FOR_SHRINKAGE || cross.size() < MIN_FRAMES_FOR_SHRINKAGE) {
        for (int f = 0; f < n; ++f)
            if (usable(f)) g[f] = g_restrained[f];
        return;
    }
    // var(d) from the median of d^2 against the median of a chi^2 with one degree of freedom, so a
    // handful of frames the fit lost control of cannot set the scale of the whole sweep.
    std::vector<double> d2_copy = d2;
    const double var_d = median_of(d2_copy) / 0.4549;
    // The cross products are signed, and a median has no useful null for a product, so the mean of
    // the middle nine tenths instead - the same purpose, the same robustness, no distributional
    // assumption.
    std::sort(cross.begin(), cross.end());
    const size_t lo = cross.size() / 20, hi = cross.size() - cross.size() / 20;
    double sum_cross = 0.0;
    for (size_t i = lo; i < hi; ++i) sum_cross += cross[i];
    const double cov_1 = hi > lo ? sum_cross / static_cast<double>(hi - lo) : 0.0;
    const double var_real = std::clamp(cov_1, 0.0, var_d);
    const double var_fit = std::max(0.0, var_d - var_real);
    // The fit's variance goes as 1/n_obs, so one number sets it for every frame.
    double mean_inv_n = 0.0;
    for (double v : inv_n) mean_inv_n += v;
    mean_inv_n /= static_cast<double>(inv_n.size());
    const double fit_var_coeff = mean_inv_n > 0.0 ? var_fit / mean_inv_n : 0.0;
    double kept_sum = 0.0;
    int kept_n = 0;
    for (int f = 0; f < n; ++f) {
        if (!usable(f)) continue;
        const double var_f = fit_var_coeff / frame_obs_count[f];
        const double kept = var_real + var_f > 0.0 ? var_real / (var_real + var_f) : 0.0;
        g[f] = g_restrained[f] * std::exp(kept * d[f]);
        kept_sum += kept;
        ++kept_n;
    }
    logger->Info("Per-frame scaling ({}): the scales carry {:.0f}% of what each frame's own "
                "observations say beyond its neighbourhood's - that deviation is {:.2f}% rms, of "
                "which {:.2f}% is shared with the next frame and the rest is the fit's own noise",
                what, 100.0 * (kept_n ? kept_sum / kept_n : 0.0), 100.0 * std::sqrt(var_d),
                100.0 * std::sqrt(var_real));
}

RotationScaleMerge::ScalingLoopOutcome RotationScaleMerge::RunScalingLoop(
        const char *what, std::vector<double> &g, const std::vector<int32_t> &frame_obs_count, int window,
        const std::function<void()> &iterate,
        const std::function<void(const std::vector<uint8_t> &, const std::vector<double> &)> &rescale) {
    // Alternating least squares on a bilinear model: the reference intensities given the scales, the
    // scales given the reference. It has one direction the data say nothing about - G -> cG with the
    // reference -> reference/c - and left alone the iteration walks along it by a constant factor
    // every round, so the scales never stop moving however many rounds they are given. The gauge is
    // therefore pinned after every iteration: G is divided by the run's typical frame scale (the
    // precision-weighted G_ref every other frame measure is read against) and the observations' corr
    // multiplied by it, which changes no relative scale and no merged intensity.
    //
    // It has a second degenerate direction, and that one is not harmless: a frame whose scale drifts
    // below its neighbours' loses its vote in the references it is fitted against (an observation's
    // weight there goes as G^2), which moves the references away from it, which drives its scale
    // further down. On a merge where every frame is measured against hundreds of reflections the
    // references barely notice one frame and the loop settles; on a fine-sliced small-molecule sweep,
    // where a frame holds two or three reflections and a rocking curve spans a dozen frames, the
    // frames at the tails of the rocking curves lost against the frames at their peaks and the loop
    // walked the bulk of the sweep down fifteen decades while reporting itself settled. So the scale
    // is restrained to be smooth over the rotation INSIDE the loop, at the window the merge already
    // smooths G over afterwards (XDS's DELPHI): every frame in a window shares the window's geometric
    // mean, so no frame can lose its vote alone, and what a frame's own observations cannot determine
    // its neighbourhood's do. The post-loop smoothing is then this same operation and is not repeated.
    //
    // The restraint is never released here: a partial's scale is the direction the collapse runs in,
    // and handing any of it back re-opens it (measured: ISa 23.8 -> 22.1 on a 360 deg, 14x merge). The
    // fulls, each a whole rocking event, have their own loop (RunFullsScalingLoop).
    //
    // The iteration converges linearly, and slowly: a round takes 5-15% off the step on most sweeps and
    // 2% on the slowest, so a loop stopped on its step stopped several steps' worth short of where it
    // was going. Each round's scales are therefore accelerated (AndersonMixing, in log G, each frame at
    // its observation count): the plain round's answer corrected by the combination of the last few
    // rounds' steps that best cancels this one. That moves no fixed point - only the path to it - and
    // it takes the loop to its answer in a quarter of the rounds and closer: on one sweep the merged
    // intensities ended 0.02% rms from the converged point, against 0.12% for the plain loop stopped at
    // the same tolerance. A frame below the credible floor (below) takes the plain round's scale. A
    // loop whose step grows is not contracting - it walks, and acceleration would only walk it faster -
    // so from that round on its rounds are plain ones.
    //
    // The loop stops when the relative scales stop moving - the rms of |log(G_new/G_old)| over the
    // frames, each weighted by its observation count and nothing else (a weight that vanishes with G
    // is what let a collapsing sweep report itself settled) - or when they stop settling: steps that
    // have not fallen over the last SCALING_STALL_WINDOW rounds, by the median trend of their logarithm,
    // are a loop on a flat or rising valley, and more rounds of it can only walk further. A steady slow
    // fall is not a stall (a rule of 'not below nine tenths of the best for five rounds' stopped a third
    // of the unsettled loops of one battery while they were still falling at 2% a round). However the
    // loop stops, it ends on the plain round with the smallest step - on a settled loop that is the
    // last round, on any other the state closest to a fixed point it reached, not wherever its walk
    // had got to. The step is the residual of the round, F(x) - x at the state the round started from,
    // so the test reads the same whether that state was a plain round's or an accelerated one. The
    // trend is read over the rounds of one map only: where the acceleration stops, its last rounds -
    // the one whose step grew among them - are no part of the plain loop's trend, and read with it they
    // stopped plain loops that were still falling (one sweep's: steps 3.4e-5, 2.0e-4 at the extrapolation
    // that failed, then 7.7e-5 and 1.0e-4 plain - stopped unsettled, where the same loop run on settles).
    // Nor is the acceleration given up for good on one round whose step grew: plain rounds that then fall
    // for a whole window are a map contracting towards a fixed point, only slowly (a nine-sweep joint merge
    // crept from 2.7e-3 to 3.1e-4 at 3% a round over seventy plain rounds and met the cap unsettled), so
    // the acceleration is taken up again, from no history.
    ScalingLoopOutcome out;
    std::vector<uint8_t> scaled_any(n_frames, 0);
    std::vector<double> g_prev(n_frames, 0.0), g_smooth;
    std::vector<int64_t> n_obs(n_frames, 0);
    std::vector<double> ratio(n_frames, 1.0);
    double best_step = INFINITY;
    std::vector<double> steps, g_best;
    AndersonMixing anderson(SCALING_ANDERSON_DEPTH);
    std::vector<double> log_g_prev(n_frames), log_g(n_frames), weight(n_frames);
    for (int it = 0; it < scaling_iter; ++it) {
        iterate();
        out.iterations = it + 1;
        for (int f = 0; f < n_frames; ++f)
            scaled_any[f] |= frame_scaled_scratch[f];
        // What each frame's corr is multiplied by: the fitted G over the G it ends the round with.
        for (int f = 0; f < n_frames; ++f)
            ratio[f] = scaled_any[f] && std::isfinite(g[f]) && g[f] > 0.0 ? g[f] : 1.0;
        // The credible floor is a fraction of the run's typical frame - the frame the gauge is pinned
        // to below, so the floor stands still while the loop runs (see DropCollapsedScales).
        for (int f = 0; f < n_frames; ++f)
            n_obs[f] = scaled_any[f] && std::isfinite(g[f]) && g[f] > 0.0 ? frame_obs_count[f] : 0;
        if (window > 1) {
            frame_scaled_scratch = scaled_any;
            ComputeSmoothGWindow(g, window, TypicalFrameScale(g, n_obs) * MIN_CREDIBLE_SCALE_RATIO, g_smooth);
            for (int f = 0; f < n_frames; ++f)
                if (scaled_any[f] && std::isfinite(g_smooth[f]) && g_smooth[f] > 0.0)
                    g[f] = g_smooth[f];
        }
        std::vector<uint8_t> usable(n_frames);
        for (int f = 0; f < n_frames; ++f) {
            usable[f] = scaled_any[f] && std::isfinite(g[f]) && g[f] > 0.0 ? 1 : 0;
            n_obs[f] = usable[f] ? frame_obs_count[f] : 0;
        }
        const double g_ref = TypicalFrameScale(g, n_obs);
        for (int f = 0; f < n_frames; ++f)
            if (usable[f]) g[f] /= g_ref;
        bool stop = false;
        if (it > 0) {
            // A frame already below the credible floor is not part of the fit's answer: the window
            // leaves it out (ComputeSmoothGWindow) and the guard after the loop drops it. Left in the
            // step, a single such frame held the rms at 0.18 and the loop was stopped as unsettled after
            // 16 rounds; with it left out the same loop settles in 23. On that sweep every loop that
            // stopped unsettled was one that went on to drop a frame. The scales are pinned to the
            // typical frame by now, so the floor is the ratio itself.
            const double g_floor = MIN_CREDIBLE_SCALE_RATIO;
            double ss = 0.0, sw = 0.0;
            int n = 0;
            for (int f = 0; f < n_frames; ++f) {
                weight[f] = 0.0;
                if (scaled_any[f] && g_prev[f] > 0.0 && g[f] > 0.0 && g[f] >= g_floor) {
                    log_g_prev[f] = std::log(g_prev[f]);
                    log_g[f] = std::log(g[f]);
                    const double d = log_g[f] - log_g_prev[f];
                    ss += frame_obs_count[f] * d * d;
                    sw += frame_obs_count[f];
                    weight[f] = frame_obs_count[f];
                    ++n;
                } else {
                    log_g_prev[f] = log_g[f] = 0.0;
                }
            }
            out.step = sw > 0.0 ? std::sqrt(ss / sw) : 0.0;
            logger->Debug("Per-frame scaling ({}): iteration {}, rms |dlogG| {:.2e} over {} frames, "
                         "gauge {:.4f}, {} restarts{}", what, it + 1, out.step, n, g_ref, anderson.Restarts(),
                         anderson.Stopped() ? ", plain" : "");
            steps.push_back(out.step);
            if (out.step < best_step) {
                best_step = out.step;
                g_best = g;
            }
            if (out.step < SCALING_TOLERANCE) {
                out.converged = true;
                stop = true;
            } else if (StepsStoppedFalling(steps)) {
                out.stalled = true;
                stop = true;
            }
            if (stop || it + 1 == scaling_iter) {
                for (int f = 0; f < n_frames; ++f)
                    if (usable[f]) g[f] = g_best[f];
            } else if (out.step < SCALING_ANDERSON_ONSET) {
                // Plain rounds that have been contracting for a whole window are a map that has a fixed point
                // after all: accelerated again, from no history.
                if (anderson.Stopped() && StepsFalling(steps)) {
                    anderson.Resume();
                    steps.clear();
                }
                // The next round starts from the accelerated scales, gauge-pinned again.
                const bool was_plain = anderson.Stopped();
                const std::vector<double> next = anderson.Next(log_g_prev, log_g, weight);
                for (int f = 0; f < n_frames; ++f)
                    if (weight[f] > 0.0) g[f] *= std::exp(next[f] - log_g[f]);
                const double g_ref_next = TypicalFrameScale(g, n_obs);
                for (int f = 0; f < n_frames; ++f)
                    if (usable[f]) g[f] /= g_ref_next;
                // From here on the rounds are plain ones, a different map from the accelerated rounds
                // before: whether it settles is read off its own rounds.
                if (!was_plain && anderson.Stopped())
                    steps.clear();
            }
        }
        for (int f = 0; f < n_frames; ++f)
            ratio[f] = usable[f] ? ratio[f] / g[f] : 1.0;
        rescale(scaled_any, ratio);
        if (stop) break;
        g_prev = g;
    }
    frame_scaled_scratch = scaled_any;
    out.best_step = best_step;
    LogScalingOutcome(what, out);
    return out;
}

void RotationScaleMerge::LogScalingOutcome(const char *what, const ScalingLoopOutcome &out) const {
    if (out.converged)
        logger->Info("Per-frame scaling ({}): settled after {} iterations (rms |dlogG| {:.1e})", what,
                    out.iterations, out.step);
    else if (out.stalled)
        logger->Warning("Per-frame scaling ({}): stopped after {} iterations - the scales stopped settling "
                       "(rms |dlogG| {:.1e}, not falling over the last {} rounds); they are left at the "
                       "round with the smallest step ({:.1e}), and everything read off this merge is read "
                       "off an unsettled state", what, out.iterations, out.step, SCALING_STALL_WINDOW,
                       out.best_step);
    else
        logger->Warning("Per-frame scaling ({}): NOT settled after the cap of {} iterations - the scales "
                       "were still moving by rms |dlogG| {:.1e} (tolerance {:.0e}); they are left at the "
                       "round with the smallest step ({:.1e}), and everything read off this merge is read "
                       "off an unsettled state", what, out.iterations, out.step, SCALING_TOLERANCE,
                       out.best_step);
}

RotationScaleMerge::ScalingLoopOutcome RotationScaleMerge::RunFullsScalingLoop(
        std::vector<double> &g, std::vector<double> &g_fit, const std::vector<int32_t> &frame_obs_count,
        const std::function<void()> &fit,
        const std::function<void(const std::vector<uint8_t> &, const std::vector<double> &)> &rescale) {
    // A full is a whole rocking event, so its frame's scale is free of the partiality model, and how
    // smooth that scale is over the rotation is left to the data rather than fixed in advance. Each
    // round fits every frame on its own fulls against the current reference, and the scale is then
    // the curve in log G that stays closest to those fits, each at its information, while bending as
    // little as possible (SmoothLogScale) - with how little chosen by how well the curve predicts
    // frames it was not fitted to (ChooseLogScaleSmoothing). A frame of hundreds of fulls is then
    // followed frame by frame, a frame of two or three is carried by its neighbours, a stretch with
    // none is bridged, and a scale that falls by a hundred over a few degrees - an absorbing crystal
    // turning edge-on - is followed where a fixed window would average across it.
    //
    // In log G about the scale s the fulls stand at, a frame's fit G says y = log s + log(G/s) at
    // information s^2 sum w^2 c^2 (the fit's information on G, carried to log G at s). A fit at or
    // below zero - a frame whose fulls hold nothing the reference expects - moves its frame one e-fold
    // down per round and no further, so that a frame the crystal stopped diffracting on walks toward
    // zero, where DropCollapsedFullScales finds it, without one round's noise throwing it there.
    //
    // A frame below the credible floor is left out of the step, as in RunScalingLoop: it walks
    // toward zero for as long as the loop runs, which is the answer, not a failure to settle. The
    // rounds are accelerated as RunScalingLoop's are, in log G with each frame at its count of fulls;
    // the frame below the floor takes the plain round's scale.
    //
    // The smoothness is chosen afresh each round only while the loop is still far out; once its step is
    // within SCALING_ANDERSON_ONSET - the round acceleration starts on - it is kept for every round after.
    // A choice made every round makes each round a different map, which has no fixed point to settle on:
    // on 149 of the 245 fulls loops that ended unsettled over one battery the choice was still jumping
    // 2x or more at the end, one sweep's cycling between two choices 300x apart for as long as the loop
    // ran. The acceleration, too, models one map.
    //
    // Nor is it chosen afresh once it has turned back (WalkSmoothing). The held-out error over the grid
    // often has two minima a few percent apart - a curve following a few frames, and one straight over
    // tens of them - and which of the two is lower depends on the scales the round started from, which
    // the last choice made. On 28 sets of one battery a loop's choice walked down a decade a round and
    // then jumped back up by four or five, every jump moving the scales by up to a factor two (rms
    // |dlogG| 0.2-0.8), so the step never came within SCALING_ANDERSON_ONSET and the loop was stopped
    // unsettled. A choice that only moves one way is left as it was; the first one that turns back is
    // kept, and the loop is one map from there on.
    ScalingLoopOutcome out;
    std::vector<double> y(n_frames), J(n_frames), g_new(n_frames), ratio(n_frames);
    std::vector<int64_t> n_obs(n_frames);
    std::vector<uint8_t> has_fulls(n_frames);
    for (int f = 0; f < n_frames; ++f) {
        n_obs[f] = frame_obs_count[f];
        has_fulls[f] = frame_obs_count[f] > 0 ? 1 : 0;
    }
    double best_step = INFINITY, lambda = 0.0;
    SmoothingWalk walk;
    std::vector<SmoothingWalk> segment_walks(segments.size());
    SmoothingWalk pooled_walk;
    std::vector<double> steps, g_best;
    AndersonMixing anderson(SCALING_ANDERSON_DEPTH);
    std::vector<double> log_g(n_frames), log_g_new(n_frames), weight(n_frames);
    for (int it = 0; it < scaling_iter; ++it) {
        fit();
        out.iterations = it + 1;
        for (int f = 0; f < n_frames; ++f) {
            const bool fitted = frame_scaled_scratch[f] && frame_info_scratch[f] > 0.0;
            J[f] = fitted ? frame_info_scratch[f] * g[f] * g[f] : 0.0;
            y[f] = std::log(g[f]);
            if (fitted)
                y[f] += g_fit[f] > 0.0 ? std::max(std::log(g_fit[f] / g[f]), -1.0) : -1.0;
        }
        std::vector<double> x;
        if (segments.empty()) {
            WalkSmoothing(walk, y, J);
            lambda = walk.lambda;
            x = SmoothLogScale(y, J, lambda);
        } else {
            x = SmoothLogScaleBySegment(y, J, segment_walks, pooled_walk);
            std::vector<double> l;
            for (const auto &w : segment_walks) l.push_back(w.lambda);
            lambda = median_of(l);
        }
        for (int f = 0; f < n_frames; ++f)
            g_new[f] = std::exp(x[f]);
        const double g_ref = TypicalFrameScale(g_new, n_obs);
        std::vector<double> scales;
        for (int f = 0; f < n_frames; ++f) {
            g_new[f] /= g_ref;
            if (has_fulls[f]) scales.push_back(g_new[f]);
        }
        const double g_floor = scales.empty() ? 0.0 : median_of(scales) * MIN_CREDIBLE_SCALE_RATIO;
        double ss = 0.0, sw = 0.0;
        for (int f = 0; f < n_frames; ++f) {
            weight[f] = 0.0;
            if (has_fulls[f] && g_new[f] >= g_floor) {
                log_g[f] = std::log(g[f]);
                log_g_new[f] = std::log(g_new[f]);
                const double d = log_g_new[f] - log_g[f];
                ss += frame_obs_count[f] * d * d;
                sw += frame_obs_count[f];
                weight[f] = frame_obs_count[f];
            } else {
                log_g[f] = log_g_new[f] = 0.0;
            }
        }
        out.step = sw > 0.0 ? std::sqrt(ss / sw) : 0.0;
        logger->Debug("Per-frame scaling (fulls): iteration {}, rms |dlogG| {:.2e}, lambda {:.3g}, gauge {:.4f}, "
                     "{} restarts{}", it + 1, out.step, lambda, g_ref, anderson.Restarts(),
                     anderson.Stopped() ? ", plain" : "");
        if (out.step < SCALING_ANDERSON_ONSET) {
            walk.kept = true;
            for (auto &w : segment_walks) w.kept = true;
            pooled_walk.kept = true;
        }
        // Stopped and ended on the best round as RunScalingLoop's loop is.
        steps.push_back(out.step);
        if (out.step < best_step) {
            best_step = out.step;
            g_best = g_new;
        }
        bool stop = false;
        if (out.step < SCALING_TOLERANCE) {
            out.converged = true;
            stop = true;
        } else if (StepsStoppedFalling(steps)) {
            out.stalled = true;
            stop = true;
        }
        if (stop || it + 1 == scaling_iter) {
            g_new = g_best;
        } else if (out.step < SCALING_ANDERSON_ONSET) {
            // As in RunScalingLoop: plain rounds contracting for a whole window are accelerated again.
            if (anderson.Stopped() && StepsFalling(steps)) {
                anderson.Resume();
                steps.clear();
            }
            // The next round starts from the accelerated scales, gauge-pinned again.
            const bool was_plain = anderson.Stopped();
            const std::vector<double> next = anderson.Next(log_g, log_g_new, weight);
            for (int f = 0; f < n_frames; ++f)
                if (weight[f] > 0.0) g_new[f] *= std::exp(next[f] - log_g_new[f]);
            const double g_ref_next = TypicalFrameScale(g_new, n_obs);
            for (int f = 0; f < n_frames; ++f) g_new[f] /= g_ref_next;
            // As in RunScalingLoop: the plain rounds from here on are judged on their own.
            if (!was_plain && anderson.Stopped())
                steps.clear();
        }
        for (int f = 0; f < n_frames; ++f)
            ratio[f] = g[f] / g_new[f];
        rescale(has_fulls, ratio);
        g = g_new;
        if (stop) break;
    }
    // The curve is the part of the scale the frames share over a rocking curve and more; what a
    // frame's own fulls say beyond it is handed back by how much of it is real (ShrinkToRestrained),
    // however the loop stopped: what is real is read off the frames themselves, and a hand-back that
    // depended on whether the last step crossed the tolerance moved ISa by 0.6 on one sweep.
    fit();
    std::vector<uint8_t> fitted(n_frames);
    for (int f = 0; f < n_frames; ++f)
        fitted[f] = frame_scaled_scratch[f] && frame_info_scratch[f] > 0.0 ? 1 : 0;
    g_new = g;
    ShrinkToRestrained("fulls", g, fitted, frame_obs_count, g_fit);
    for (int f = 0; f < n_frames; ++f)
        if (fitted[f] && std::isfinite(g_fit[f]) && g_fit[f] > 0.0) g_new[f] = g_fit[f];
    const double g_ref = TypicalFrameScale(g_new, n_obs);
    for (int f = 0; f < n_frames; ++f) {
        g_new[f] /= g_ref;
        ratio[f] = g[f] / g_new[f];
    }
    rescale(has_fulls, ratio);
    g = g_new;
    frame_scaled_scratch = has_fulls;
    out.best_step = best_step;
    std::vector<double> positive;
    for (double j : J)
        if (j > 0.0) positive.push_back(j);
    if (!positive.empty() && lambda > 0.0)
        logger->Info("Per-frame scaling (fulls): smoothness chosen by cross-validation over the frames - "
                    "a frame's scale is carried over about {:.0f} frames", std::pow(lambda / median_of(positive), 0.25));
    LogScalingOutcome("fulls", out);
    return out;
}

std::vector<float> RotationScaleMerge::FullsCorr() const {
    // Four bytes of each eighty-byte Obs, over hundreds of megabytes, several times a Run: on all threads.
    TimingMark walk_mark(*logger, "rsm/w corr walk");
    std::vector<float> c(fulls.size());
    ParallelChunks(static_cast<int>(fulls.size()), ThreadsForWork(fulls.size(), nthreads), [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i) c[i] = fulls[i].corr;
    });
    return c;
}

void RotationScaleMerge::BuildDecayTerms(int n_groups, DecayTerms &t, const std::vector<float> &corr) const {
    // Same filter the passes that read these terms apply, so the compacted array IS the sequence each of
    // them walked. Chunk boundaries depend on nothing but the length and the worker count, so the array
    // comes out in fulls order on every run.
    auto usable = [&](size_t i) {
        const Obs &o = fulls[i];
        return o.group >= 0 && corr[i] > 0.0f && std::isfinite(corr[i]) && (o.d > 0.0f)
               && o.partiality >= min_partiality;
    };
    const size_t nf = fulls.size();
    const int nch = static_cast<int>(ThreadsForWork(nf, nthreads));
    auto cpart = [nf, nch](int c) { return nf * static_cast<size_t>(c) / static_cast<size_t>(nch); };
    std::vector<size_t> off(nch + 1, 0);
    ParallelChunks(nch, nthreads, [&](int clo, int chi) {
        for (int c = clo; c < chi; ++c) {
            size_t keep = 0;
            for (size_t i = cpart(c); i < cpart(c + 1); ++i)
                if (usable(i)) ++keep;
            off[c + 1] = keep;
        }
    });
    for (int c = 0; c < nch; ++c) off[c + 1] += off[c];
    t.term.resize(off[nch]);
    ParallelChunks(nch, nthreads, [&](int clo, int chi) {
        for (int c = clo; c < chi; ++c) {
            size_t w = off[c];
            for (size_t i = cpart(c); i < cpart(c + 1); ++i) {
                if (!usable(i)) continue;
                const Obs &o = fulls[i];
                t.term[w++] = {o.I, o.sigma, corr[i], o.d, o.image_number, o.frame, o.group};
            }
        }
    });
    t.g_start.assign(n_groups + 1, 0);
    for (const DecayTerm &d : t.term) ++t.g_start[d.group + 1];
    for (int g = 0; g < n_groups; ++g) t.g_start[g + 1] += t.g_start[g];
    t.gterm.resize(t.term.size());
    std::vector<int32_t> fill(t.g_start.begin(), t.g_start.end() - 1);
    for (const DecayTerm &d : t.term) t.gterm[fill[d.group]++] = d;
}

std::vector<double> RotationScaleMerge::FrameMeanS2(const DecayTerms &t) const {
    std::vector<double> sw(n_frames, 0.0), sws2(n_frames, 0.0);
    for (const DecayTerm &o : t.term) {
        if (!(o.I > 0.0f)) continue;
        const double w = (static_cast<double>(o.I) / o.sigma) * (static_cast<double>(o.I) / o.sigma);
        sw[o.frame] += w;
        sws2[o.frame] += w / (4.0 * static_cast<double>(o.d) * o.d);
    }
    std::vector<double> m(n_frames, 0.0);
    for (int f = 0; f < n_frames; ++f)
        if (sw[f] > 0.0) m[f] = sws2[f] / sw[f];
    return m;
}

bool RotationScaleMerge::RefineDecay(int n_groups, std::vector<float> &corr) {
    // Radiation damage weakens later frames more at higher resolution - a resolution x time (Debye-Waller)
    // systematic the resolution-flat per-frame G leaves in. Model it as a single global relative-B rate:
    //   ln(I_ref / I_obs) = slope * (frame - frame_center) * (s^2 - <s^2>_frame),   s^2 = 1/(4 d^2),
    // slope = 2 dB/dframe, with s^2 about the frame's own mean because the per-frame G already holds the
    // frame's average scale - applied about s^2 = 0 the correction would move that average a second time,
    // fitted (inverse-variance-of-log weighted) against the merged reference.
    //
    // The fit is dominated by strong LOW-res reflections and EXTRAPOLATED to high s^2, so a slope fitted to
    // noise / aggregate structure (not real per-reflection decay) would amplify into a high-res
    // mis-correction and worsen the symmetry-equivalent scatter that sets ISa. An opt-in correction must
    // never add noise where its systematic is absent (a low-dose reference set), so the slope is
    // CROSS-VALIDATED: fit on even-frame fulls and score the held-out odd-frame equivalent agreement (a
    // sigma-independent Rmeas-like metric), and vice versa. Real decay generalizes across the split (both
    // held-out scores improve); a noise slope does not. Apply the full-data slope only if the mean held-out
    // agreement strictly improves; else it is a no-op.
    if (fulls.empty() || n_frames <= 0)
        return false;
    const double fcenter = 0.5 * n_frames;
    auto s2_of = [](float d) { return d > 0.0f ? 1.0 / (4.0 * static_cast<double>(d) * d) : 0.0; };
    auto usable = [&](int i) {
        const Obs &o = fulls[i];
        return o.group >= 0 && corr[i] > 0.0f && std::isfinite(corr[i]) && (o.d > 0.0f)
               && o.partiality >= min_partiality;
    };
    // Where an observation sits on the dose axis: its frame, or with several sweeps its place in the dose
    // order the data put them in (MeasureSegmentDose).
    auto dose = [&](const auto &o) {
        return segments.empty() ? static_cast<double>(o.image_number)
                                : frame_dose[o.frame] + (o.image_number - static_cast<float>(o.frame));
    };
    // s^2 about the frame's mean (FrameMeanS2): the per-frame G has the frame's average already.
    std::vector<double> frame_s2;
    auto s2c = [&](const auto &o) { return s2_of(o.d) - frame_s2[o.frame]; };
    auto decay_factor = [&](const auto &o, double slope) {
        return std::exp(slope * (dose(o) - fcenter) * s2c(o));
    };

    // The fields the seven passes below read (three slope fits, four held-out scores), pulled out of the
    // fat records once, with the group-ordered copy that lets the per-group references run on all
    // threads. See BuildDecayTerms: the compacted array is walked in fulls order and a group's terms are
    // still summed in fulls order, so every sum here is formed exactly as the serial walks formed it.
    // The monitor's terms where it has just built them (decay_terms_kept).
    DecayTerms t;
    if (decay_terms_kept_valid)
        t = std::move(decay_terms_kept);
    else
        BuildDecayTerms(n_groups, t, corr);
    decay_terms_kept = {};
    decay_terms_kept_valid = false;
    if (!segments.empty())
        MeasureSegmentDose(t, n_groups);
    frame_s2 = FrameMeanS2(t);
    const int nt = static_cast<int>(ThreadsForWork(t.term.size(), nthreads));
    std::vector<double> sw(n_groups), swI(n_groups);

    // Fit the global slope over the subset {frame&1 == parity} (parity < 0 = all fulls), using an
    // inverse-variance reference built from that same subset. slope*factor applied to the current corr.
    // The reference is rebuilt with the current slope applied and the line fitted again, until the slope
    // settles: fitted once against the uncorrected reference, which holds the decay itself, the slope
    // came out at half of a 0 -> 40 A^2 ramp and at 90 % of a 0 -> 10 A^2 one. From the second round on,
    // the line is also fitted Cauchy-reweighted, as ScaleOnTheFly fits a per-image scale: each
    // observation's weight is 1 / (v + e^2 / k^2), v the variance of its log ratio and e its miss of the
    // current line. At the plain inverse-variance weights, 1 / v, the observations a powder ring inflated
    // over part of a sweep are the strongest there are, and they took the slope to the clamp.
    int slope_rounds = 0;
    auto fit_slope = [&](int parity) -> double {
        constexpr double DECAY_ROBUST_K = 3.0;
        constexpr double DECAY_SETTLED_B = 0.01;   // A^2 over the run
        using Lin = std::array<double, 5>;   // Sw, Sx, Sy, Sxx, Sxy
        double icept = 0.0, slope = 0.0;
        for (slope_rounds = 1; slope_rounds <= 30; ++slope_rounds) {
            ParallelChunks(n_groups, nt, [&](int glo, int ghi) {
                for (int g = glo; g < ghi; ++g) {
                    double s_w = 0.0, s_wI = 0.0;
                    for (int k = t.g_start[g]; k < t.g_start[g + 1]; ++k) {
                        const DecayTerm &o = t.gterm[k];
                        if (parity >= 0 && (o.frame & 1) != parity) continue;
                        const double c = o.corr * decay_factor(o, slope);
                        const double sc = static_cast<double>(o.sigma) * c, w = 1.0 / (sc * sc);
                        s_w += w; s_wI += w * static_cast<double>(o.I) * c;
                    }
                    sw[g] = s_w; swI[g] = s_wI;
                }
            });
            const bool robust = slope_rounds > 1;
            const Lin S = FixedBlockSum(static_cast<int>(t.term.size()), nthreads, Lin{},
                                        [&](Lin &a, int k) {
                const DecayTerm &o = t.term[k];
                if ((parity >= 0 && (o.frame & 1) != parity) || sw[o.group] <= 0.0) return;
                const double Iref = swI[o.group] / sw[o.group];
                const double Is = static_cast<double>(o.I) * o.corr, sc = static_cast<double>(o.sigma) * o.corr;
                if (!std::isfinite(Iref) || Iref <= 0.0 || !(Is > 0.0)) return;
                const double x = (dose(o) - fcenter) * s2c(o), y = std::log(Iref / Is);
                const double e = y - icept - slope * x;
                const double v = (sc / Is) * (sc / Is);
                const double w = 1.0 / (robust ? v + e * e / (DECAY_ROBUST_K * DECAY_ROBUST_K) : v);
                a[0] += w; a[1] += w * x; a[2] += w * y; a[3] += w * x * x; a[4] += w * x * y;
            }, [](Lin &a, const Lin &b) { for (int j = 0; j < 5; ++j) a[j] += b[j]; });
            const double Sw = S[0], Sx = S[1], Sy = S[2], Sxx = S[3], Sxy = S[4];
            const double var = (Sw > 0.0) ? Sxx - Sx * Sx / Sw : 0.0;
            if (!(var > 0.0))
                return 0.0;
            const double prev = slope;
            // Clamp only to guard against a near-collinear (var ~ 0) blow-up; generous enough to reach very
            // strong damage (slope = 2 dB/dframe, so +-1.0 admits total relative-B up to ~n_frames/2 A^2).
            slope = std::clamp((Sxy - Sx * Sy / Sw) / var, -1.0, 1.0);
            icept = (Sy - slope * Sx) / Sw;
            if (std::fabs(slope - prev) * 0.5 * n_frames <= DECAY_SETTLED_B)
                break;
        }
        return slope;
    };
    // Rmeas-like (sigma-INDEPENDENT) disagreement of the equivalents over the subset {frame&1 == parity}
    // when `slope` is applied, scored against that subset's own reference (no leakage): sum|Is-Iref|/sum|Iref|.
    // Scoring on the studentized deviation instead would let the slope "improve" the held-out chi^2 by
    // reshaping sigma - it scales sigma up on late / high-angle frames, down-weighting them - without
    // actually tightening the intensities; a fractional metric cannot be gamed that way. This mirrors the
    // absorption / modulation gate in ApplyCellSurface (which was switched off studentized chi^2 for the
    // same reason); the reference is still the inverse-variance mean.
    auto subset_disagreement = [&](int parity, double slope) -> double {
        ParallelChunks(n_groups, nt, [&](int glo, int ghi) {
            for (int g = glo; g < ghi; ++g) {
                double s_w = 0.0, s_wI = 0.0;
                for (int k = t.g_start[g]; k < t.g_start[g + 1]; ++k) {
                    const DecayTerm &o = t.gterm[k];
                    if ((o.frame & 1) != parity) continue;
                    const double f = decay_factor(o, slope);
                    const double Is = static_cast<double>(o.I) * o.corr * f;
                    const double sc = static_cast<double>(o.sigma) * o.corr * f;
                    const double w = 1.0 / (sc * sc);
                    s_w += w; s_wI += w * Is;
                }
                sw[g] = s_w; swI[g] = s_wI;
            }
        });
        using ND = std::array<double, 2>;
        const ND nd = FixedBlockSum(static_cast<int>(t.term.size()), nthreads, ND{}, [&](ND &a, int k) {
            const DecayTerm &o = t.term[k];
            if ((o.frame & 1) != parity || sw[o.group] <= 0.0) return;
            const double Iref = swI[o.group] / sw[o.group];
            const double Is = static_cast<double>(o.I) * o.corr * decay_factor(o, slope);
            if (!std::isfinite(Iref) || Iref <= 0.0) return;
            a[0] += std::abs(Is - Iref); a[1] += Iref;
        }, [](ND &a, const ND &b) { a[0] += b[0]; a[1] += b[1]; });
        const double num = nd[0], den = nd[1];
        return den > 0.0 ? num / den : 0.0;
    };

    // A meaningful radiation-damage relative-B accrues several A^2 across a dataset. Below a physical floor
    // the decay is negligible and "correcting" it only adds per-equivalent perturbation noise (equivalents
    // sit at the same s^2 but different frames, so the correction spreads them) - net harmful. slope =
    // 2 dB/dframe, so the total relative-B change across the run is |slope/2 * n_frames|.
    constexpr double DECAY_MIN_DELTA_B = 2.0;   // A^2, minimum total relative-B over the run to engage
    if (!segments.empty()) {
        // Two hypotheses of how damage accrued over several sweeps, decided on held-out frames: a B rising
        // linearly along the dose order (frame_dose), or one B per sweep - a step at each sweep boundary,
        // flat within a sweep. Both are regressions of y = ln(I_ref / I_obs) on s^2 = 1/(4 d^2), the ramp
        // on x = (dose - centre) s^2, the steps on x = s^2 with a slope per sweep, at the weights the slope
        // fit above uses and within each frame (below). Each is fitted on the even frames and its
        // weighted squared residual taken on the odd ones, against their own reference, and the other way
        // round; the hypothesis that predicts the held-out frames better is applied, where it beats no
        // decay at all by the margin a correction has to clear on one sweep (and the physical floor).
        // The held-out frames' residual is read at weights fixed by the observations, so a correction
        // cannot win by reshaping sigma.
        using Sums = std::array<double, 5>;   // Sw, Sx, Sy, Sxx, Sxy
        struct Line { double a = 0.0, b = 0.0; };
        auto line_of = [](const Sums &S) {
            Line l;
            const double var = S[0] > 0.0 ? S[3] - S[1] * S[1] / S[0] : 0.0;
            if (var > 0.0) l.b = (S[4] - S[1] * S[2] / S[0]) / var;
            if (S[0] > 0.0) l.a = (S[2] - l.b * S[1]) / S[0];
            return l;
        };
        auto reference = [&](int parity) {
            std::fill(sw.begin(), sw.end(), 0.0);
            std::fill(swI.begin(), swI.end(), 0.0);
            for (const DecayTerm &o : t.term) {
                if (parity >= 0 && (o.frame & 1) != parity) continue;
                const double sc = static_cast<double>(o.sigma) * o.corr, w = 1.0 / (sc * sc);
                sw[o.group] += w;
                swI[o.group] += w * static_cast<double>(o.I) * o.corr;
            }
        };
        // Every term of `parity` with its y and weight against the current reference.
        auto for_terms = [&](int parity, const auto &fn) {
            for (const DecayTerm &o : t.term) {
                if ((parity >= 0 && (o.frame & 1) != parity) || sw[o.group] <= 0.0) continue;
                const double Iref = swI[o.group] / sw[o.group];
                const double Is = static_cast<double>(o.I) * o.corr, sc = static_cast<double>(o.sigma) * o.corr;
                if (!std::isfinite(Iref) || Iref <= 0.0 || !(Is > 0.0)) continue;
                fn(o, std::log(Iref / Is), (Is / sc) * (Is / sc));
            }
        };
        auto x_ramp = [&](const DecayTerm &o) { return (dose(o) - fcenter) * s2_of(o.d); };
        // The terms of `parity` with y and both x taken about their frame's weighted mean: each frame has a
        // scale of its own (the per-frame G), which took up its part of the B averaged over its
        // reflections, so only how y varies with resolution WITHIN a frame is decay.
        struct Point { int32_t seg; double w, y, xr, xs; };
        auto points = [&](int parity) {
            reference(parity);
            std::vector<Point> pts;
            std::vector<int32_t> frame;
            std::vector<std::array<double, 4>> mean(n_frames, std::array<double, 4>{});   // Sw, Sy, Sxr, Sxs
            for_terms(parity, [&](const DecayTerm &o, double y, double w) {
                pts.push_back({frame_segment[o.frame], w, y, x_ramp(o), s2_of(o.d)});
                frame.push_back(o.frame);
                auto &m = mean[o.frame];
                m[0] += w; m[1] += w * y; m[2] += w * pts.back().xr; m[3] += w * pts.back().xs;
            });
            for (size_t k = 0; k < pts.size(); ++k) {
                const auto &m = mean[frame[k]];
                pts[k].y -= m[1] / m[0]; pts[k].xr -= m[2] / m[0]; pts[k].xs -= m[3] / m[0];
            }
            return pts;
        };
        struct Fit { double ramp = 0.0; std::vector<double> step; };
        auto fit = [&](int parity) {
            Sums r{};
            std::vector<Sums> st(segments.size(), Sums{});
            for (const Point &q : points(parity)) {
                r[0] += q.w; r[1] += q.w * q.xr; r[2] += q.w * q.y; r[3] += q.w * q.xr * q.xr; r[4] += q.w * q.xr * q.y;
                Sums &a = st[q.seg];
                a[0] += q.w; a[1] += q.w * q.xs; a[2] += q.w * q.y; a[3] += q.w * q.xs * q.xs; a[4] += q.w * q.xs * q.y;
            }
            Fit out{line_of(r).b, {}};
            for (const Sums &a : st) out.step.push_back(line_of(a).b);
            return out;
        };
        // Held-out weighted squared residuals of no decay, the ramp and the steps.
        auto score = [&](int test, const Fit &m, std::array<double, 3> &ssr) {
            for (const Point &q : points(test)) {
                const double e1 = q.y - m.ramp * q.xr, e2 = q.y - m.step[q.seg] * q.xs;
                ssr[0] += q.w * q.y * q.y; ssr[1] += q.w * e1 * e1; ssr[2] += q.w * e2 * e2;
            }
        };
        std::array<double, 3> ssr{};
        const Fit even = fit(0), odd = fit(1);
        score(1, even, ssr);
        score(0, odd, ssr);
        const Fit all = fit(-1);

        const double slope = all.ramp;   // the slope decay_factor applies
        std::vector<double> b(segments.size());
        double b_mid = 0.0, b_lo = INFINITY, b_hi = -INFINITY;
        for (size_t k = 0; k < segments.size(); ++k) {
            b[k] = 0.5 * all.step[k];
            b_mid += b[k] * segments[k].n_frames / static_cast<double>(n_frames);
            b_lo = std::min(b_lo, b[k]);
            b_hi = std::max(b_hi, b[k]);
        }
        const double delta_lin = std::fabs(0.5 * slope * n_frames), delta_step = b_hi - b_lo;
        const bool lin_ok = delta_lin >= DECAY_MIN_DELTA_B && ssr[1] < (1.0 - CV_MIN_RELATIVE_GAIN) * ssr[0];
        const bool step_ok = delta_step >= DECAY_MIN_DELTA_B && ssr[2] < (1.0 - CV_MIN_RELATIVE_GAIN) * ssr[0];
        const bool use_step = step_ok && (!lin_ok || ssr[2] < ssr[1]);
        const bool use_lin = lin_ok && !use_step;
        segment_decay_model = use_step ? "per-sweep B" : use_lin ? "dose-linear" : "none";
        const double rel = ssr[0] > 0.0 ? 100.0 / ssr[0] : 0.0;
        logger->Info("Decay over {} sweeps, held-out residual against no decay: dose-linear (dB = {:.2f} A^2 over "
                    "the dose order) {:.1f}%, one B per sweep (spread {:.2f} A^2) {:.1f}% => {}", segments.size(),
                    delta_lin, ssr[1] * rel, delta_step, ssr[2] * rel, segment_decay_model);
        if (use_step || use_lin)
            ParallelChunks(static_cast<int>(fulls.size()), ThreadsForWork(fulls.size(), nthreads), [&](int lo, int hi) {
                for (int i = lo; i < hi; ++i) {
                    if (!usable(i)) continue;
                    const Obs &o = fulls[i];
                    const double f = use_step ? std::exp(2.0 * (b[frame_segment[o.frame]] - b_mid) * s2c(o))
                                              : decay_factor(o, slope);
                    corr[i] = static_cast<float>(corr[i] * f);
                }
            });
        return use_step || use_lin;
    }
    const double slope = fit_slope(-1);
    const int rounds = slope_rounds;
    const double total_delta_B = std::fabs(0.5 * slope * n_frames);
    if (total_delta_B < DECAY_MIN_DELTA_B) {
        logger->Info("Decay correction: negligible radiation damage (total dB = {:.2f} A^2 < {:.1f}, skipped)",
                    total_delta_B, DECAY_MIN_DELTA_B);
        return false;
    }
    // And require the slope to cross-validate by a clear margin: fit on even frames, score the held-out
    // odd equivalents (and vice versa). Real damage generalizes; a fluke does not.
    const double base = subset_disagreement(1, 0.0) + subset_disagreement(0, 0.0);
    const double gain = base - (subset_disagreement(1, fit_slope(0)) + subset_disagreement(0, fit_slope(1)));
    if (!(gain > CV_MIN_RELATIVE_GAIN * base)) {
        logger->Info("Decay correction: not cross-validated (dB = {:.2f} A^2, held-out gain {:.1f}%, skipped)",
                    total_delta_B, 100.0 * gain / std::max(base, 1e-30));
        return false;
    }
    ParallelChunks(static_cast<int>(fulls.size()), ThreadsForWork(fulls.size(), nthreads), [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i)
            if (usable(i))
                corr[i] = static_cast<float>(corr[i] * decay_factor(fulls[i], slope));
    });
    logger->Info("Decay correction: total relative-B = {:.2f} A^2 over run (dB/dframe = {:.2e}, {} in {} round(s), "
                "cross-validated)", 0.5 * slope * n_frames, 0.5 * slope, rounds > 30 ? "NOT settled" : "settled",
                std::min(rounds, 30));
    return true;
}

std::vector<double> RotationScaleMerge::SegmentB(const DecayTerms &t, int n_groups, int parity) const {
    // Per segment, the inverse-variance-of-log weighted slope of ln(I_ref / I_obs) against
    // s^2 = 1/(4 d^2), which is 2 B, with an intercept of its own (the scale is the per-frame G's), over
    // the frames of `parity` (< 0: all) against a reference made of the same frames. NaN where a segment
    // has nothing to fit.
    const size_t ns = segments.size();
    std::vector<double> sw(n_groups, 0.0), swI(n_groups, 0.0);
    for (const DecayTerm &o : t.term) {
        if (parity >= 0 && (o.frame & 1) != parity) continue;
        const double sc = static_cast<double>(o.sigma) * o.corr, w = 1.0 / (sc * sc);
        sw[o.group] += w;
        swI[o.group] += w * static_cast<double>(o.I) * o.corr;
    }
    std::vector<std::array<double, 5>> S(ns, std::array<double, 5>{});   // Sw, Sx, Sy, Sxx, Sxy
    for (const DecayTerm &o : t.term) {
        if ((parity >= 0 && (o.frame & 1) != parity) || sw[o.group] <= 0.0) continue;
        const double Iref = swI[o.group] / sw[o.group];
        const double Is = static_cast<double>(o.I) * o.corr, sc = static_cast<double>(o.sigma) * o.corr;
        if (!std::isfinite(Iref) || Iref <= 0.0 || !(Is > 0.0)) continue;
        const double w = (Is / sc) * (Is / sc);
        const double x = 1.0 / (4.0 * static_cast<double>(o.d) * o.d), y = std::log(Iref / Is);
        auto &a = S[frame_segment[o.frame]];
        a[0] += w; a[1] += w * x; a[2] += w * y; a[3] += w * x * x; a[4] += w * x * y;
    }
    std::vector<double> b(ns, NAN);
    for (size_t k = 0; k < ns; ++k) {
        const auto &a = S[k];
        const double var = a[0] > 0.0 ? a[3] - a[1] * a[1] / a[0] : 0.0;
        if (var > 0.0)
            b[k] = 0.5 * (a[4] - a[1] * a[2] / a[0]) / var;
    }
    return b;
}

int RotationScaleMerge::RefineSegmentResolutionScale(int n_groups) {
    // A scale per sweep and resolution shell against the other sweeps, as XSCALE puts each data set on the
    // others as a function of resolution: Kabsch (2010) Acta Cryst. D66, 133-144.
    // One B per sweep is a straight line in s^2, fitted on the log ratios at their (I/sigma)^2 weights, so the
    // strong low-resolution reflections set it. What a damaged sweep loses beyond that line - measured on a
    // multi-sweep set: tens of percent between sweeps in the outer shells, with the B applied, where the sweeps
    // agreed to 1% at lower resolution - stays between the sweeps, and as each sweep measures one
    // hand of a reflection mostly in one half of its turns, it becomes a difference between the hands. Here
    // each sweep's mean intensity per shell is brought onto the other sweeps' over the reflections they share:
    // the ratio of the two sums, unweighted and with every observation in, so the weak shells where the sweeps
    // differ are counted. Its gauge is the merge's own: in each shell the scales average to one over the
    // observations. The loss also grows WITHIN a sweep, along its frames (measured: a quarter of a shell's
    // intensity between the first and the last turn of a long sweep, at the resolution where it sets in), so
    // the sweep may also be cut into blocks of frames with a scale per block and shell, linear between the
    // blocks' centres as between the shells'.
    // Which of these is decided on reflections the fit did not see: the unique reflections are split in two, the
    // scales fitted on one half, and every observation of the other half predicted from the other sweeps'
    // observations of the same reflection - with the scales and without. The scales also enter the anomalous
    // differences, which are formed within each sweep, so each hypothesis is scored on them too: on the held-out
    // reflections, each sweep's difference of the two hands predicted from the other sweeps' differences.
    // The scale per sweep is the model XSCALE applies to every data set, and it is kept unless either prediction
    // gets worse with it by more than twice its error (measured: on a set of small wedges it raised the anomalous
    // density at the known sites by half a sigma where the held-out intensities could not tell it from none).
    // Blocks of frames have to earn their place: their intensities' prediction better by more than twice its
    // error, the anomalous differences' no worse. Measured on four public multi-sweep sets, the blocks predicted
    // the intensities better and the anomalous differences worse (by 2-15% of their chi^2), and cost 0.13-0.18
    // sigma of anomalous density at the known sites.
    constexpr int NSHELL = 10;
    DecayTerms t;
    BuildDecayTerms(n_groups, t, FullsCorr());
    const int ns = static_cast<int>(segments.size());
    if (t.term.size() < static_cast<size_t>(NSHELL * ns * 10))
        return 0;
    auto s2_of = [](float d) { return 1.0 / (4.0 * static_cast<double>(d) * d); };
    // Shells of equal count in s^2, and the curve linear in s^2 between their centres, flat beyond.
    std::vector<double> edge, centre(NSHELL, 0.0);
    {
        std::vector<double> x;
        for (const DecayTerm &o : t.term) x.push_back(s2_of(o.d));
        std::sort(x.begin(), x.end());
        for (int k = 1; k < NSHELL; ++k) edge.push_back(x[k * x.size() / NSHELL]);
        for (int k = 0; k < NSHELL; ++k) {
            const size_t lo = k * x.size() / NSHELL, hi = (k + 1) * x.size() / NSHELL;
            centre[k] = std::accumulate(x.begin() + lo, x.begin() + hi, 0.0) / static_cast<double>(hi - lo);
        }
    }
    auto shell_of = [&](double x) {
        return static_cast<int>(std::upper_bound(edge.begin(), edge.end(), x) - edge.begin());
    };
    // The scales c hold NSHELL values per row, a row being a block of a sweep: nb blocks per sweep, the
    // sweep's frames cut into nb equal runs, row = segment * nb + block.
    auto blocks = [&](const std::vector<double> &c) { return static_cast<int>(c.size()) / (ns * NSHELL); };
    auto row_of = [&](const DecayTerm &o, int nb) {
        const SweepSegment &g = segments[frame_segment[o.frame]];
        return frame_segment[o.frame] * nb + std::min(nb - 1, (o.frame - g.first_frame) * nb / g.n_frames);
    };
    auto shell_curve = [&](const std::vector<double> &c, int row, double x) {
        const double *v = &c[static_cast<size_t>(row) * NSHELL];
        if (x <= centre[0]) return v[0];
        if (x >= centre[NSHELL - 1]) return v[NSHELL - 1];
        const int k = static_cast<int>(std::upper_bound(centre.begin(), centre.end(), x) - centre.begin()) - 1;
        const double u = (x - centre[k]) / (centre[k + 1] - centre[k]);
        return v[k] + u * (v[k + 1] - v[k]);
    };
    // The log scale of an observation: linear between the centres of its sweep's blocks, flat beyond.
    auto curve = [&](const std::vector<double> &c, int32_t frame, float d) {
        const int nb = blocks(c), s = frame_segment[frame];
        const SweepSegment &g = segments[s];
        const double u = std::clamp((frame - g.first_frame + 0.5) * nb / g.n_frames - 0.5, 0.0, nb - 1.0);
        const int b = std::min(static_cast<int>(u), nb - 1), b1 = std::min(b + 1, nb - 1);
        const double x = s2_of(d), v = u - b;
        return (1.0 - v) * shell_curve(c, s * nb + b, x) + v * shell_curve(c, s * nb + b1, x);
    };
    auto scale = [&](const std::vector<double> &c, const DecayTerm &o) { return std::exp(curve(c, o.frame, o.d)); };
    // Each observation's reference at the scales c, in group order (t.gterm): the inverse-variance mean of the
    // OTHER sweeps' observations of its reflection, and its variance; NaN where no other sweep measured it.
    // Against a merge that holds the sweep itself, a sweep's error is partly its own reference. With them, each
    // observation's scale.
    const int nt = static_cast<int>(ThreadsForWork(t.term.size(), nthreads));
    const int nk = static_cast<int>(t.gterm.size());
    std::vector<double> ref(nk), ref_var(nk), scl(nk);
    std::vector<int8_t> shell(nk);
    ParallelChunks(nk, nt, [&](int lo, int hi) {
        for (int k = lo; k < hi; ++k) shell[k] = static_cast<int8_t>(shell_of(s2_of(t.gterm[k].d)));
    });
    // The Bijvoet pairs the observations belong to, and their hand: the observations in t.gterm order, grouped
    // by pair (pair_order, pair_start). With the hands merged a pair is one group, with them apart two.
    std::vector<uint8_t> hand(nk);
    std::vector<int32_t> pair_order(nk), pair_start;
    {
        std::vector<int32_t> term_full;   // the fulls BuildDecayTerms kept, in t.term order
        for (size_t i = 0; i < fulls.size(); ++i) {
            const Obs &o = fulls[i];
            if (o.group >= 0 && o.corr > 0.0f && std::isfinite(o.corr) && o.d > 0.0f && o.partiality >= min_partiality)
                term_full.push_back(static_cast<int32_t>(i));
        }
        std::vector<int32_t> fill(t.g_start.begin(), t.g_start.end() - 1), gterm_full(nk);
        for (size_t j = 0; j < term_full.size(); ++j) gterm_full[fill[t.term[j].group]++] = term_full[j];
        const HKLKeyGenerator keygen(/*merge_friedel=*/false, Group());
        std::vector<uint64_t> pair_key(nk);
        ParallelChunks(nk, nt, [&](int lo, int hi) {
            for (int k = lo; k < hi; ++k) {
                const Obs &o = fulls[gterm_full[k]];
                const HKLKey key = keygen(o.h, o.k, o.l);
                hand[k] = key.plus ? 0 : 1;
                pair_key[k] = HKLKey{key.h, key.k, key.l, true}.pack();
            }
        });
        std::iota(pair_order.begin(), pair_order.end(), 0);
        std::stable_sort(pair_order.begin(), pair_order.end(),
                         [&](int32_t a, int32_t b) { return pair_key[a] < pair_key[b]; });
        for (int j = 0; j < nk; ++j)
            if (j == 0 || pair_key[pair_order[j]] != pair_key[pair_order[j - 1]]) pair_start.push_back(j);
        pair_start.push_back(nk);
    }
    const int n_pairs = static_cast<int>(pair_start.size()) - 1;
    auto references = [&](const std::vector<double> &c) {
        std::fill(ref.begin(), ref.end(), NAN);
        std::fill(ref_var.begin(), ref_var.end(), NAN);
        ParallelChunks(n_groups, nt, [&](int glo, int ghi) {
            struct Own { int32_t seg; double w, wI; };
            std::vector<Own> own;   // per sweep of the group
            for (int g = glo; g < ghi; ++g) {
                own.clear();
                double W = 0.0, WI = 0.0;
                for (int k = t.g_start[g]; k < t.g_start[g + 1]; ++k) {
                    const DecayTerm &o = t.gterm[k];
                    const double f = scl[k] = scale(c, o), sc = static_cast<double>(o.sigma) * o.corr * f;
                    const double w = 1.0 / (sc * sc);
                    const double wI = w * static_cast<double>(o.I) * o.corr * f;
                    const int32_t seg = frame_segment[o.frame];
                    auto it = std::find_if(own.begin(), own.end(), [&](const Own &e) { return e.seg == seg; });
                    if (it == own.end()) own.push_back({seg, w, wI});
                    else { it->w += w; it->wI += wI; }
                    W += w; WI += wI;
                }
                if (own.size() < 2)
                    continue;
                for (int k = t.g_start[g]; k < t.g_start[g + 1]; ++k) {
                    const int32_t seg = frame_segment[t.gterm[k].frame];
                    const Own &e = *std::find_if(own.begin(), own.end(), [&](const Own &x) { return x.seg == seg; });
                    ref[k] = (WI - e.wI) / (W - e.w);
                    ref_var[k] = 1.0 / (W - e.w);
                }
            }
        });
    };
    // The unique reflections split in two halves; half < 0 is all of them.
    auto in_half = [](int32_t group, int half) { return half < 0 || (group & 1) == half; };
    // Per (row, shell), over the observations of `half` at the scales c: the sum of their references, of the
    // observations and of their variances, and the count.
    struct Cell { double ref = 0.0, obs = 0.0, var = 0.0, n = 0.0; };
    auto cells = [&](int half, const std::vector<double> &c) {
        references(c);
        const int nb = blocks(c);
        return FixedBlockSum(nk, nthreads, std::vector<Cell>(c.size()), [&](std::vector<Cell> &out, int k) {
            const DecayTerm &o = t.gterm[k];
            if (!in_half(o.group, half) || !std::isfinite(ref[k]))
                return;
            const double sc = static_cast<double>(o.sigma) * o.corr * scl[k];
            Cell &e = out[static_cast<size_t>(row_of(o, nb)) * NSHELL + shell[k]];
            e.ref += ref[k];
            e.obs += static_cast<double>(o.I) * o.corr * scl[k];
            e.var += sc * sc;
            e.n += 1.0;
        }, [](std::vector<Cell> &a, const std::vector<Cell> &b) {
            for (size_t i = 0; i < a.size(); ++i) {
                a[i].ref += b[i].ref; a[i].obs += b[i].obs; a[i].var += b[i].var; a[i].n += b[i].n;
            }
        });
    };
    // A shell of a block is measured where its observations' sum is clear of their noise (three sigma); weak
    // or empty shells - a wedge that does not reach the resolution - get no scale of their own.
    auto measured = [](const Cell &e) { return e.ref > 0.0 && e.obs > 3.0 * std::sqrt(e.var); };
    // Each round moves every measured cell by half its log ratio to the other sweeps, until none moves by 0.1%:
    // the others move towards it as it moves towards them, and moved the whole way two sweeps would only swap
    // places. A shell left unmeasured then takes the scale of the block's nearest measured one.
    auto fit = [&](int half, int nb) {
        const int nrow = ns * nb;
        std::vector<double> c(static_cast<size_t>(nrow) * NSHELL, 0.0);
        std::vector<Cell> e;
        for (int round = 0; round < 30; ++round) {
            e = cells(half, c);
            double moved = 0.0;
            for (int k = 0; k < NSHELL; ++k) {
                double sn = 0.0, snc = 0.0;
                for (int r = 0; r < nrow; ++r) {
                    const size_t i = static_cast<size_t>(r) * NSHELL + k;
                    if (!measured(e[i])) continue;
                    const double step = 0.5 * std::log(e[i].ref / e[i].obs);
                    c[i] += step;
                    moved = std::max(moved, std::fabs(step));
                    sn += e[i].n;
                    snc += e[i].n * c[i];
                }
                for (int r = 0; r < nrow; ++r)
                    if (sn > 0.0 && measured(e[static_cast<size_t>(r) * NSHELL + k]))
                        c[static_cast<size_t>(r) * NSHELL + k] -= snc / sn;
            }
            if (moved < 1e-3)
                break;
        }
        for (int r = 0; r < nrow; ++r) {
            double *v = &c[static_cast<size_t>(r) * NSHELL];
            const Cell *m = &e[static_cast<size_t>(r) * NSHELL];
            for (int k = 0; k < NSHELL; ++k) {
                if (measured(m[k])) continue;
                for (int d = 1; d < NSHELL; ++d) {
                    if (k - d >= 0 && measured(m[k - d])) { v[k] = v[k - d]; break; }
                    if (k + d < NSHELL && measured(m[k + d])) { v[k] = v[k + d]; break; }
                }
            }
        }
        return c;
    };
    // chi^2 of the observations of `half` against their references, each at its own variance, over every
    // observation of a reflection another sweep measured - the same observations whatever the scales - per
    // reflection (0 for one not in `half`).
    auto chi2 = [&](int half, const std::vector<double> &c) {
        references(c);
        std::vector<double> out(n_groups, 0.0);
        ParallelChunks(n_groups, nt, [&](int glo, int ghi) {
            for (int g = glo; g < ghi; ++g)
                for (int k = t.g_start[g]; k < t.g_start[g + 1]; ++k) {
                    const DecayTerm &o = t.gterm[k];
                    if (!in_half(o.group, half) || !std::isfinite(ref[k]))
                        continue;
                    const double sc = static_cast<double>(o.sigma) * o.corr * scl[k];
                    const double e = static_cast<double>(o.I) * o.corr * scl[k] - ref[k];
                    out[g] += e * e / (sc * sc + ref_var[k]);
                }
        });
        return out;
    };
    // Per pair whose reflections are all in `half`, at the scales the last references() applied: each sweep's
    // difference of the hands D = <I+> - <I-> (inverse-variance means), against the inverse-variance mean of the
    // other sweeps' D, as a chi^2 summed over the sweeps that measured both hands.
    auto anomalous_chi2 = [&](int half) {
        std::vector<double> out(n_pairs, 0.0);
        ParallelChunks(n_pairs, nt, [&](int plo, int phi) {
            std::vector<std::array<double, 4>> sums(ns);   // per sweep: sum w and sum w I of each hand
            std::vector<std::array<double, 2>> d;          // per sweep with both hands: D and its variance
            for (int p = plo; p < phi; ++p) {
                bool in = true;
                std::fill(sums.begin(), sums.end(), std::array<double, 4>{});
                for (int j = pair_start[p]; j < pair_start[p + 1] && in; ++j) {
                    const int k = pair_order[j];
                    const DecayTerm &o = t.gterm[k];
                    in = in_half(o.group, half);
                    const double sc = static_cast<double>(o.sigma) * o.corr * scl[k], w = 1.0 / (sc * sc);
                    auto &a = sums[frame_segment[o.frame]];
                    a[2 * hand[k]] += w;
                    a[2 * hand[k] + 1] += w * static_cast<double>(o.I) * o.corr * scl[k];
                }
                if (!in) continue;
                d.clear();
                double W = 0.0, WD = 0.0;
                for (const auto &a : sums)
                    if (a[0] > 0.0 && a[2] > 0.0) {
                        const double D = a[1] / a[0] - a[3] / a[2], v = 1.0 / a[0] + 1.0 / a[2];
                        d.push_back({D, v});
                        W += 1.0 / v;
                        WD += D / v;
                    }
                if (d.size() < 2) continue;
                for (const auto &[D, v] : d) {
                    const double w_other = W - 1.0 / v, D_other = (WD - D / v) / w_other;
                    out[p] += (D - D_other) * (D - D_other) / (v + 1.0 / w_other);
                }
            }
        });
        return out;
    };
    // Every reflection's chi^2 and every pair's anomalous chi^2 with the scales fitted on the half it is not in.
    const std::vector<double> none(static_cast<size_t>(ns) * NSHELL, 0.0);
    struct HeldOut { std::vector<double> x, anom; };
    auto held_out = [&](int nb) {
        HeldOut h{chi2(0, nb == 0 ? none : fit(1, nb)), anomalous_chi2(0)};
        const std::vector<double> x1 = chi2(1, nb == 0 ? none : fit(0, nb)), a1 = anomalous_chi2(1);
        for (int g = 0; g < n_groups; ++g) h.x[g] += x1[g];
        for (int p = 0; p < n_pairs; ++p) h.anom[p] += a1[p];
        return h;
    };
    // How much lower the chi^2 b is than a, and its standard error over the reflections (or pairs).
    auto gain = [&](const std::vector<double> &a, const std::vector<double> &b) {
        double s = 0.0, ss = 0.0;
        const size_t n = a.size();
        for (size_t g = 0; g < n; ++g) { const double d = a[g] - b[g]; s += d; ss += d * d; }
        return std::pair{s, std::sqrt(std::max(0.0, ss - s * s / std::max<size_t>(n, 1)))};
    };
    auto total = [](const std::vector<double> &x) { return std::accumulate(x.begin(), x.end(), 0.0); };
    // The hypotheses, simplest first: no scale, one per sweep and shell, one per block of 2 and of 4 of a sweep's
    // frames and shell. The scale per sweep is taken unless it raises the held-out chi^2 by more than twice the
    // error of the difference over the reflections; blocks over the hypothesis before them where they lower it by
    // more than twice that error (and, where nothing was taken before, by the margin) - the within-sweep loss
    // sits in the weak shells, a small part of the whole chi^2, but measured well. Any of them only where the
    // anomalous differences' held-out chi^2 does not rise by more than twice its error over the pairs.
    HeldOut best = held_out(0);
    const double sum_none = total(best.x), anom_none = total(best.anom);
    int nb = 0;   // the hypothesis taken: blocks per sweep, 0 for no scale
    std::string text;
    for (int h : {1, 2, 4}) {
        HeldOut x = held_out(h);
        const auto [d, se] = gain(best.x, x.x);
        const auto [da, sea] = gain(best.anom, x.anom);
        text += fmt::format("{}{} block{} {:.2f}% ({:+.2f}% +- {:.2f}%; anomalous {:+.2f}% +- {:.2f}%)",
                            text.empty() ? "" : ", ", h, h == 1 ? "" : "s", 100.0 * total(x.x) / sum_none,
                            -100.0 * d / sum_none, 100.0 * se / sum_none, -100.0 * da / std::max(anom_none, 1e-300),
                            100.0 * sea / std::max(anom_none, 1e-300));
        const bool taken = nb == 0 && h == 1 ? d >= -2.0 * se
                                             : d > 2.0 * se && (nb > 0 || d > CV_MIN_RELATIVE_GAIN * total(best.x));
        if (taken && da >= -2.0 * sea) {
            nb = h;
            best = std::move(x);
        }
    }
    if (nb == 0) {
        logger->Info("Resolution scale per sweep against the other sweeps, held-out reflections' chi^2 against none "
                     "(change against the hypothesis before; the anomalous differences' chi^2 likewise): {} => not applied",
                     text);
        return 0;
    }
    const std::vector<double> c = fit(-1, nb);
    text += fmt::format(" => applied with {} block{}:", nb, nb == 1 ? "" : "s");
    for (int s = 0; s < ns; ++s) {
        double lo = INFINITY, hi = -INFINITY;
        for (int b = 0; b < nb; ++b) {
            lo = std::min(lo, c[static_cast<size_t>(s * nb + b) * NSHELL + NSHELL - 1]);
            hi = std::max(hi, c[static_cast<size_t>(s * nb + b) * NSHELL + NSHELL - 1]);
        }
        text += nb == 1 ? fmt::format(" segment {} {:.3f}", s + 1, std::exp(lo))
                        : fmt::format(" segment {} {:.3f}-{:.3f}", s + 1, std::exp(lo), std::exp(hi));
    }
    logger->Info("Resolution scale per sweep against the other sweeps, held-out reflections' chi^2 against none "
                 "(change against the hypothesis before; the anomalous differences' chi^2 likewise): {} at {:.2f} A",
                 text, 0.5 / std::sqrt(centre[NSHELL - 1]));
    ParallelChunks(static_cast<int>(fulls.size()), ThreadsForWork(fulls.size(), nthreads), [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i) {
            Obs &o = fulls[i];
            if (o.group >= 0 && o.corr > 0.0f && std::isfinite(o.corr) && o.d > 0.0f && o.partiality >= min_partiality)
                o.corr = static_cast<float>(o.corr * std::exp(curve(c, o.frame, o.d)));
        }
    });
    return nb;
}

void RotationScaleMerge::MeasureSegmentDose(const DecayTerms &t, int n_groups) {
    // A relative B per data set against the joint merge, as XSCALE fits it: Kabsch (2010) Acta Cryst.
    // D66, 133-144; the dose read from it: Diederichs (2006) Acta Cryst. D62, 96-101.
    // Radiation damage raises the relative B of a sweep collected later, so the B factors of the
    // segments against their joint merge give the order the crystal took the dose in - read from the
    // data, not from the order the sweeps were given in or the times their headers state. Per segment,
    // the inverse-variance-of-log weighted slope of ln(I_ref / I_obs) against s^2 = 1/(4 d^2) is 2 B,
    // with an intercept of its own (the scale is the per-frame G's). The least damaged segment is B = 0,
    // and its frames start the dose axis.
    const size_t ns = segments.size();
    const std::vector<double> b = SegmentB(t, n_groups, -1);
    // A segment with nothing to measure keeps its place in the input order, after the measured ones.
    std::vector<int> order(ns);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](int p, int q) {
        if (std::isfinite(b[p]) != std::isfinite(b[q])) return std::isfinite(b[p]);
        return std::isfinite(b[p]) && b[p] < b[q];
    });
    const double b0 = std::isfinite(b[order[0]]) ? b[order[0]] : 0.0;
    frame_dose.assign(n_frames, 0.0);
    double offset = 0.0;
    std::string text;
    for (size_t rank = 0; rank < ns; ++rank) {
        const int k = order[rank];
        const SweepSegment &seg = segments[k];
        for (int32_t f = seg.first_frame; f < seg.first_frame + seg.n_frames; ++f)
            frame_dose[f] = offset + (f - seg.first_frame);
        offset += seg.n_frames;
        segment_results[k].relative_b = b[k] - b0;
        segment_results[k].dose_rank = static_cast<int>(rank);
        text += fmt::format("{}segment {} (B {:+.2f} A^2)", rank == 0 ? "" : ", ", k + 1, b[k] - b0);
    }
    logger->Info("Dose order of the {} sweep segments, from their relative B against the joint merge: {}",
                ns, text);
}

void RotationScaleMerge::WalkSmoothing(SmoothingWalk &walk, const std::vector<double> &y,
                                       const std::vector<double> &J,
                                       const std::vector<std::pair<int, int>> &ranges) const {
    if (walk.kept) return;
    const double lambda = ChooseLogScaleSmoothing(y, J, std::max(1, rocking_event_frames_at_start), nthreads,
                                                  ranges);
    // A grid step is half a decade; the grid itself drifts a little with the typical J between rounds.
    const int direction = walk.lambda <= 0.0 ? 0 : lambda > 1.5 * walk.lambda ? 1 : lambda < walk.lambda / 1.5 ? -1 : 0;
    if (direction != 0 && direction == -walk.direction)
        walk.kept = true;
    if (direction != 0)
        walk.direction = direction;
    walk.lambda = lambda;
}

std::vector<double> RotationScaleMerge::SmoothLogScaleBySegment(const std::vector<double> &y,
                                                                const std::vector<double> &J,
                                                                std::vector<SmoothingWalk> &walks,
                                                                SmoothingWalk &pooled) const {
    // A segment with too few frames of information to choose its smoothness by cross-validation on its own -
    // one wedge of a few frames, a crystal of a serial collection - would otherwise get no curve at all, a
    // free scale per frame from a frame's few weak fulls: the least restrained scale exactly where the frames
    // say least. On forty 5 deg wedges of microcrystals (ten frames, a hundred weak fulls a frame, most of them
    // measured once) most wedges got no curve, the scales never settled and whole frames walked below the
    // credible floor. Such segments are smoothed each on its
    // own, at the one smoothness their frames choose together: the same crystal form, beam and goniometer,
    // so what the frames of one wedge cannot say about how a scale moves over the rotation, the frames of
    // all of them can.
    const auto frames_of_information = [&](const SweepSegment &seg) {
        return std::count_if(J.begin() + seg.first_frame, J.begin() + seg.first_frame + seg.n_frames,
                             [](double j) { return j > 0.0; });
    };
    std::vector<double> x(y.size()), y_short, J_short;
    std::vector<std::pair<int, int>> short_ranges;
    std::vector<size_t> short_segments;
    for (size_t k = 0; k < segments.size(); ++k) {
        const SweepSegment &seg = segments[k];
        const auto lo = y.begin() + seg.first_frame, hi = lo + seg.n_frames;
        const auto jlo = J.begin() + seg.first_frame;
        if (frames_of_information(seg) < 2 * CV_FOLDS) {
            short_ranges.emplace_back(static_cast<int>(y_short.size()), seg.n_frames);
            short_segments.push_back(k);
            y_short.insert(y_short.end(), lo, hi);
            J_short.insert(J_short.end(), jlo, jlo + seg.n_frames);
            continue;
        }
        const std::vector<double> ys(lo, hi), Js(jlo, jlo + seg.n_frames);
        WalkSmoothing(walks[k], ys, Js);
        const std::vector<double> xs = SmoothLogScale(ys, Js, walks[k].lambda);
        std::copy(xs.begin(), xs.end(), x.begin() + seg.first_frame);
    }
    if (!short_segments.empty())
        WalkSmoothing(pooled, y_short, J_short, short_ranges);
    for (size_t i = 0; i < short_segments.size(); ++i) {
        const SweepSegment &seg = segments[short_segments[i]];
        walks[short_segments[i]].lambda = pooled.lambda;
        const auto lo = y.begin() + seg.first_frame, jlo = J.begin() + seg.first_frame;
        const std::vector<double> ys(lo, lo + seg.n_frames), Js(jlo, jlo + seg.n_frames);
        const std::vector<double> xs = SmoothLogScale(ys, Js, pooled.lambda);
        std::copy(xs.begin(), xs.end(), x.begin() + seg.first_frame);
    }
    return x;
}

// A^2, the bound the Gauss-Seidel solve clamps each batch's relative-B to. It is a numerical guard against
// divergence, never an answer: a run of identical values in the solved curve means the solve reached the
// bound, not that the crystal did anything. The CORRECTION keeps the tight bound it was tuned with; the
// MONITOR is given room a real relative-B cannot reach, and drops any batch that lands on it anyway - a
// number the user reads as radiation damage has to be a measurement.
constexpr double RELATIVE_B_MAX = 50.0;
constexpr double RELATIVE_B_MAX_MONITOR = 200.0;

std::vector<double> RotationScaleMerge::SolveCurvatureSmoothedB(const std::vector<double> &num,
                                                               const std::vector<double> &den,
                                                               double b_max, double ridge) const {
    // Solve for a SMOOTH per-batch relative-B from the per-batch normal equations for b (num_c, den_c, such
    // that the batch on its own reads b_c = num_c/den_c). A per-batch regression alone over-fits: a relative-B is
    // a low-curvature function of dose / orientation, but an unconstrained fit chases resolution-correlated
    // noise into a rough, oscillating curve. So minimise data-fidelity PLUS a second-difference (curvature)
    // penalty  sum_c den_c (b_c - num_c/den_c)^2 + mu * sum_c (b_{c-1} - 2 b_c + b_{c+1})^2, which leaves a
    // straight RAMP untouched but suppresses oscillation, solving the small SPD normal system A b = num,
    // A = diag(den + lambda) + mu * D^T D, by Gauss-Seidel (n_batch <= a few tens). Not anchored - callers set
    // the gauge (zero-mean for the correction, low-dose reference for the monitor).
    constexpr double RELATIVE_B_CURVATURE_K = 8.0;   // curvature penalty weight (x the median batch leverage)
    const int n_batch = static_cast<int>(num.size());
    std::vector<double> dsorted(den);
    std::sort(dsorted.begin(), dsorted.end());
    const double med_den = dsorted.empty() ? 0.0 : dsorted[dsorted.size() / 2];
    const double lambda = ridge * med_den;               // ridge ~ 10% of the median batch leverage
    const double mu = RELATIVE_B_CURVATURE_K * med_den;  // curvature penalty
    std::vector<double> A(static_cast<size_t>(n_batch) * n_batch, 0.0);
    auto Aat = [&](int i, int j) -> double & { return A[static_cast<size_t>(i) * n_batch + j]; };
    for (int c = 0; c < n_batch; ++c) Aat(c, c) = den[c] + lambda;
    constexpr int st[3] = {-1, 0, 1};
    constexpr double sv[3] = {1.0, -2.0, 1.0};   // second-difference stencil
    for (int c = 1; c < n_batch - 1; ++c)
        for (int a = 0; a < 3; ++a)
            for (int b2 = 0; b2 < 3; ++b2)
                Aat(c + st[a], c + st[b2]) += mu * sv[a] * sv[b2];
    std::vector<double> b(n_batch, 0.0);
    for (int it = 0; it < 100; ++it)
        for (int c = 0; c < n_batch; ++c) {
            if (!(Aat(c, c) > 0.0)) continue;
            double s = num[c];
            for (int j = 0; j < n_batch; ++j)
                if (j != c) s -= Aat(c, j) * b[j];
            b[c] = std::clamp(s / Aat(c, c), -b_max, b_max);
        }
    return b;
}

std::vector<double> RotationScaleMerge::FitRelativeBCurve(const DecayTerms &t, const std::vector<double> &frame_s2,
                                                         int n_groups, int n_batch, int frames_per_batch,
                                                         int gparity) const {
    // Fit one relative-B per batch over the ASU-group subset {group&1 == gparity} (gparity < 0 = all fulls),
    // against an inverse-variance reference built from that same subset (no leakage). Per batch the model is
    // y = ln(I_ref / I_obs) = b * (s^2 - <s^2>_frame): the per-frame G already holds each frame's average,
    // so b only tilts a frame about its own mean s^2 (FrameMeanS2), and the data term is
    // b_c = sum(w s^2 y) / sum(w s^2 s^2) with s^2 taken about that mean; SolveCurvatureSmoothedB then
    // smooths it. Finally subtract the leverage-weighted mean: a constant B is a global Wilson-B degenerate
    // with overall scale, and cannot change equivalent agreement (within one ASU group every equivalent sits
    // at the same s^2, so only b VARYING between batches moves the merge). Drives the per-batch correction.
    auto s2_of = [](float d) { return d > 0.0f ? 1.0 / (4.0 * static_cast<double>(d) * d) : 0.0; };
    auto batch_of = [&](const DecayTerm &o) { return std::min(n_batch - 1, o.frame / frames_per_batch); };

    std::vector<double> sw(n_groups), swI(n_groups);
    ParallelChunks(n_groups, static_cast<int>(ThreadsForWork(t.term.size(), nthreads)), [&](int glo, int ghi) {
        for (int g = glo; g < ghi; ++g) {
            double s_w = 0.0, s_wI = 0.0;
            if (gparity < 0 || (g & 1) == gparity)
                for (int k = t.g_start[g]; k < t.g_start[g + 1]; ++k) {
                    const DecayTerm &o = t.gterm[k];
                    const double sc = static_cast<double>(o.sigma) * o.corr, w = 1.0 / (sc * sc);
                    s_w += w; s_wI += w * static_cast<double>(o.I) * o.corr;
                }
            sw[g] = s_w; swI[g] = s_wI;
        }
    });
    using Batches = std::array<std::vector<double>, 2>;   // num, den per batch
    const Batches nd = FixedBlockSum(static_cast<int>(t.term.size()), nthreads,
                                     Batches{std::vector<double>(n_batch, 0.0), std::vector<double>(n_batch, 0.0)},
                                     [&](Batches &a, int k) {
        const DecayTerm &o = t.term[k];
        if ((gparity >= 0 && (o.group & 1) != gparity) || sw[o.group] <= 0.0) return;
        const double Iref = swI[o.group] / sw[o.group];
        const double Is = static_cast<double>(o.I) * o.corr, sc = static_cast<double>(o.sigma) * o.corr;
        if (!std::isfinite(Iref) || Iref <= 0.0 || !(Is > 0.0)) return;
        const double w = (Is / sc) * (Is / sc);
        const double s2 = s2_of(o.d) - frame_s2[o.frame], y = std::log(Iref / Is);
        a[0][batch_of(o)] += w * s2 * y; a[1][batch_of(o)] += w * s2 * s2;
    }, AddArrays<2>);
    const std::vector<double> &num = nd[0], &den = nd[1];
    std::vector<double> b = SolveCurvatureSmoothedB(num, den, RELATIVE_B_MAX);
    double dw = 0.0, dbw = 0.0;
    for (int c = 0; c < n_batch; ++c) { dw += den[c]; dbw += den[c] * b[c]; }
    const double bmean = dw > 0.0 ? dbw / dw : 0.0;
    for (auto &v : b) v -= bmean;
    return b;
}

void RotationScaleMerge::MeasureRadiationDamageB(int n_groups) {
    // Radiation-damage MONITOR (report-only): measure the per-batch relative Debye-Waller B on the scaled
    // fulls BEFORE any correction, so it captures how the high-resolution scattering power fades with
    // accumulated dose. Crucially the reference is the PRISTINE LOW-DOSE crystal (first ~10% of frames), not
    // the whole-run mean: a group measured both early and late then contributes ln(I_early / I_late) vs s^2,
    // whose slope is the ADDED B - an absolute, correctly-signed damage read (positive = high-res fades).
    // A whole-run-mean reference inverts on heavily damaged data (the surviving late high-res reflections
    // look strong against a mean dominated by the frames where they had already faded). Stores the first->last
    // relative-B change (the headline "B-factor difference") and the per-batch curve; never touches corr.
    // A batch the data cannot measure reads NaN, and the headline is left NaN unless a straight line
    // actually describes the curve - what the user reads has to be a measurement or nothing.
    rad_damage_delta_b = std::numeric_limits<double>::quiet_NaN();
    rad_damage_b_batch.clear();
    rad_damage_batch_deg = 0.0;
    if (fulls.empty() || n_frames <= 0)
        return;
    const auto gon = x.GetGoniometer();
    const double osc_deg = gon ? std::fabs(gon->GetIncrement_deg()) : 0.0;
    if (!(osc_deg > 1e-6))
        return;
    const int frames_per_batch = std::max(1, static_cast<int>(std::lround(MONITOR_BATCH_DEG / osc_deg)));
    const int n_batch = std::max(1, (n_frames + frames_per_batch - 1) / frames_per_batch);
    if (n_batch < 2)   // a single batch is a global Wilson-B (degenerate with scale) - nothing to monitor
        return;
    auto s2_of = [](float d) { return d > 0.0f ? 1.0 / (4.0 * static_cast<double>(d) * d) : 0.0; };
    auto usable = [&](const Obs &o) {
        return o.group >= 0 && o.corr > 0.0f && std::isfinite(o.corr) && (o.d > 0.0f)
               && o.partiality >= min_partiality;
    };
    auto batch_of = [&](const DecayTerm &o) { return std::min(n_batch - 1, o.frame / frames_per_batch); };

    // The fields the three walks below read, pulled out of the fat records once, with the group-ordered
    // copy the low-dose reference runs over (BuildDecayTerms), kept for RefineDecay.
    DecayTerms &t = decay_terms_kept;
    BuildDecayTerms(n_groups, t, FullsCorr());
    decay_terms_kept_valid = true;
    const int nt = static_cast<int>(ThreadsForWork(t.term.size(), nthreads));

    // The weight of an observation in the means below is 1 / corr^2 - what its scaled intensity weighs were every
    // sigma the same before scaling - and not its own 1 / sigma^2. A sigma grows with the counts of its own
    // observation, so an inverse-variance mean gives the upward fluctuations less weight and reads low, the more the
    // weaker the reflections: high-resolution intensity that seems to have faded in every batch but the reference,
    // where an observation is compared with itself. Simulated without damage that read +4 A^2 (of this slope).
    // Low-dose reference: group means over the first ~10% of frames (>= 1 batch).
    const int ref_frames = std::max(frames_per_batch, n_frames / 10);
    std::vector<double> sw0(n_groups), swI0(n_groups);
    ParallelChunks(n_groups, nt, [&](int glo, int ghi) {
        for (int g = glo; g < ghi; ++g) {
            double s_w = 0.0, s_wI = 0.0;
            for (int k = t.g_start[g]; k < t.g_start[g + 1]; ++k) {
                const DecayTerm &o = t.gterm[k];
                if (o.frame >= ref_frames) continue;
                const double w = 1.0 / (static_cast<double>(o.corr) * o.corr);
                s_w += w; s_wI += w * static_cast<double>(o.I) * o.corr;
            }
            sw0[g] = s_w; swI0[g] = s_wI;
        }
    });
    // Resolution shells of equal occupancy in s^2, from a strided sample of the fulls - the per-batch fit
    // regresses on the shell means, and an equal-WIDTH grid leaves the low-resolution shells (the ones that
    // still carry signal in a weak batch) with almost no reflections.
    constexpr int MONITOR_SHELLS = 10;
    constexpr double MONITOR_MIN_SHELL_ISIGMA = 3.0;   // pooled I/sigma a shell needs to be worth fitting
    std::vector<double> sample;
    for (size_t i = 0; i < fulls.size(); i += 1 + fulls.size() / 200000)
        if (usable(fulls[i])) sample.push_back(s2_of(fulls[i].d));
    if (static_cast<int>(sample.size()) < MONITOR_SHELLS)
        return;
    std::sort(sample.begin(), sample.end());
    auto edges_over = [&](size_t n) {
        std::vector<double> e(MONITOR_SHELLS - 1);
        for (int k = 1; k < MONITOR_SHELLS; ++k) e[k - 1] = sample[n * k / MONITOR_SHELLS];
        return e;
    };
    std::vector<double> edge = edges_over(sample.size());
    auto shell_of = [&](double s2) {
        return static_cast<int>(std::upper_bound(edge.begin(), edge.end(), s2) - edge.begin());
    };
    // The grid has to sit inside the range the crystal actually diffracted to. A merged resolution range
    // can reach well past the signal - a limit taken from another program, a generous default - and shells
    // spread over all of it would spend most of the grid on noise, leaving a batch with too few to fit at
    // all. Pooled over the whole run a shell either has signal or it has none, so walk out to the first
    // that has none and lay the shells inside that.
    using Shells = std::array<std::vector<double>, 2>;   // rw, rwI per shell
    const Shells r_shell = FixedBlockSum(static_cast<int>(t.term.size()), nthreads,
            Shells{std::vector<double>(MONITOR_SHELLS, 0.0), std::vector<double>(MONITOR_SHELLS, 0.0)},
            [&](Shells &a, int j) {
        const DecayTerm &o = t.term[j];
        const double sc = static_cast<double>(o.sigma) * o.corr, w = 1.0 / (sc * sc);
        const int k = shell_of(s2_of(o.d));
        a[0][k] += w; a[1][k] += w * static_cast<double>(o.I) * o.corr;
    }, AddArrays<2>);
    const std::vector<double> &rw = r_shell[0], &rwI = r_shell[1];
    int n_live = 0;
    while (n_live < MONITOR_SHELLS && rw[n_live] > 0.0
           && rwI[n_live] / std::sqrt(rw[n_live]) >= MONITOR_MIN_SHELL_ISIGMA)
        ++n_live;
    if (n_live == 0)   // nothing in the run is strong enough to measure a resolution-dependent fade on
        return;
    if (n_live < MONITOR_SHELLS)
        edge = edges_over(std::upper_bound(sample.begin(), sample.end(), edge[n_live - 1]) - sample.begin());

    // Per (batch, shell): the pooled observation, its variance and its low-dose reference. The pooling
    // has to happen BEFORE the logarithm. ln(I_ref / I_obs) of a SINGLE observation is unbounded and biased
    // downwards as soon as I/sigma approaches 1 - the observation sits in the response and in its own weight,
    // and the I_obs > 0 the logarithm needs keeps only the upward half of the noise. Simulated on a batch
    // with no relative-B at all, that bias alone reads -28 A^2 at <I/sigma> = 0.3 and pins the fit to the
    // clamp; on a genuinely decayed batch it grows with dose until it reverses the sign of the answer
    // (-29 A^2 where the truth is +30). Pooling first holds the same simulations to under 1 A^2. A shell
    // mean is well determined where a single observation is not, admits negative intensities, and carries
    // its own I/sigma - which is what says whether the batch can be measured at all.
    const int n_cell = n_batch * MONITOR_SHELLS;
    using Cells = std::array<std::vector<double>, 5>;   // sw, swI, swR, sws2, variance of swI per (batch, shell)
    const std::vector<double> zero_cells(n_cell, 0.0);
    const Cells cells = FixedBlockSum(static_cast<int>(t.term.size()), nthreads,
                                      Cells{zero_cells, zero_cells, zero_cells, zero_cells, zero_cells},
                                      [&](Cells &a, int j) {
        const DecayTerm &o = t.term[j];
        if (sw0[o.group] <= 0.0) return;
        const double Iref = swI0[o.group] / sw0[o.group];
        if (!std::isfinite(Iref)) return;
        const double s2 = s2_of(o.d), sc = static_cast<double>(o.sigma) * o.corr;
        const double w = 1.0 / (static_cast<double>(o.corr) * o.corr);
        const int i = batch_of(o) * MONITOR_SHELLS + shell_of(s2);
        a[0][i] += w; a[1][i] += w * static_cast<double>(o.I) * o.corr; a[2][i] += w * Iref; a[3][i] += w * s2;
        a[4][i] += w * w * sc * sc;
    }, AddArrays<5>);
    const std::vector<double> &sw = cells[0], &swI = cells[1], &swR = cells[2], &sws2 = cells[3], &svI = cells[4];
    // Per batch: slope of ln(<I_ref0> / <I_obs>) against s^2 over the shells that hold signal, weighted by
    // the shell's own (I/sigma)^2 since that is the precision of its log. Fitted WITH an intercept and the
    // normal equations centred, so that only the resolution-DEPENDENT part reaches the curve: a batch that
    // is simply dimmer than the run - an attenuated beam, a mis-fitted frame scale - moves the intercept,
    // and calling that radiation damage is the error this monitor exists to avoid. A shell too weak to
    // measure, and a batch with too few shells left to carry a slope, are absent rather than estimated.
    constexpr int MONITOR_MIN_SHELLS = 4;              // shells a batch needs for a slope and an intercept
    std::vector<double> num(n_batch, 0.0), den(n_batch, 0.0);
    std::vector<uint8_t> measured(n_batch, 0);
    for (int c = 0; c < n_batch; ++c) {
        double sw2 = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
        int n_shell = 0;
        for (int k = 0; k < MONITOR_SHELLS; ++k) {
            const int i = c * MONITOR_SHELLS + k;
            if (!(sw[i] > 0.0)) continue;
            const double pI = swI[i] / sw[i], pR = swR[i] / sw[i], isig = swI[i] / std::sqrt(svI[i]);
            if (!(pI > 0.0) || !(pR > 0.0) || isig < MONITOR_MIN_SHELL_ISIGMA) continue;
            const double s2 = sws2[i] / sw[i], y = std::log(pR / pI), w = isig * isig;
            sw2 += w; sx += w * s2; sy += w * y; sxx += w * s2 * s2; sxy += w * s2 * y;
            ++n_shell;
        }
        if (n_shell < MONITOR_MIN_SHELLS)
            continue;
        const double lever = sxx - sx * sx / sw2;
        if (!(lever > 0.0))
            continue;
        num[c] = sxy - sx * sy / sw2; den[c] = lever; measured[c] = 1;
    }
    std::vector<double> b = SolveCurvatureSmoothedB(num, den, RELATIVE_B_MAX_MONITOR, 0.0);
    for (int c = 0; c < n_batch; ++c)
        if (std::fabs(b[c]) >= RELATIVE_B_MAX_MONITOR) measured[c] = 0;
    // I falls as exp(-2 B s^2), so the slope of ln(I_ref / I) against s^2 is 2 B: reported is B, the
    // Debye-Waller B that the Wilson B and the decay correction are in.
    for (double &v : b) v *= 0.5;
    // Anchor so the reference batches read ~0 (b = added B relative to the low-dose start). With no
    // measured batch at the start of the run there is nothing to measure the rest of it against.
    const int n_ref_batch = std::max(1, ref_frames / frames_per_batch);
    double ref_mean = 0.0;
    int n_ref = 0;
    for (int c = 0; c < n_ref_batch && c < n_batch; ++c)
        if (measured[c]) { ref_mean += b[c]; ++n_ref; }
    if (n_ref == 0)
        return;
    ref_mean /= n_ref;
    rad_damage_batch_deg = MONITOR_BATCH_DEG;
    rad_damage_b_batch.resize(n_batch);
    for (int c = 0; c < n_batch; ++c)
        rad_damage_b_batch[c] = measured[c] ? static_cast<float>(b[c] - ref_mean)
                                            : std::numeric_limits<float>::quiet_NaN();

    // Headline: the relative-B change across the measured part of the run, from a least-squares linear trend
    // of the curve - but reported only where that line DESCRIBES the curve, explaining at least half of its
    // variance. Radiation damage is progressive, so a real one is a trend; a disturbance confined to part of
    // the sweep is not, and summarising it first->last invents a decay that never happened. A curve flat to
    // within an A^2 is reported whatever its R^2 - there the answer is "no damage" and the shape of
    // the remaining wiggle is not a question. Positive = high-res fades with dose = damage.
    constexpr double MONITOR_TREND_FLAT_B = 1.0;         // A^2, scatter at which the curve is simply flat
    constexpr double MONITOR_TREND_UNEXPLAINED = 0.5;    // ... else the line must explain half the variance
    double sx = 0, sy = 0, sxx = 0, sxy = 0, n = 0;
    int first = -1, last = -1;
    for (int c = 0; c < n_batch; ++c) {
        if (!measured[c]) continue;
        const double y = b[c] - ref_mean;
        sx += c; sy += y; sxx += double(c) * c; sxy += double(c) * y; n += 1;
        if (first < 0) first = c;
        last = c;
    }
    const double det = n * sxx - sx * sx;
    if (!(det > 0.0))
        return;
    const double slope = (n * sxy - sx * sy) / det, icept = (sy - slope * sx) / n, ymean = sy / n;
    double ssr = 0.0, sst = 0.0;
    for (int c = 0; c < n_batch; ++c)
        if (measured[c]) {
            const double y = b[c] - ref_mean;
            ssr += (y - icept - slope * c) * (y - icept - slope * c);
            sst += (y - ymean) * (y - ymean);
        }
    if (ssr <= MONITOR_TREND_UNEXPLAINED * sst || ssr <= n * MONITOR_TREND_FLAT_B * MONITOR_TREND_FLAT_B)
        rad_damage_delta_b = slope * (last - first);
}

namespace {
    // Running median over `window` frames. A median rather than a mean because the real per-frame scale
    // moves fast (its median frame-to-frame step in log is ~0.06) and one dead frame inside a good stretch
    // must not drag the window down.
    // Over the frames [lo, hi] only - the sweep the data span, so that frames trimmed off its ends
    // (empty, and reading 0) do not drag down the medians of the frames beside them. Outside the span
    // a frame keeps its own value.
    std::vector<double> RunningMedian(const std::vector<double> &v, int window, int lo, int hi) {
        const int n = static_cast<int>(v.size()), half = window / 2;
        std::vector<double> out(v), buf;
        for (int i = std::max(0, lo); i <= std::min(n - 1, hi); ++i) {
            buf.assign(v.begin() + std::max(lo, i - half), v.begin() + std::min(hi + 1, i + half + 1));
            const size_t mid = buf.size() / 2;
            std::nth_element(buf.begin(), buf.begin() + mid, buf.end());
            out[i] = buf[mid];
        }
        return out;
    }

    // Least-squares fit of one cos(k*t)/sin(k*t) pair to `y` over the frames flagged in `use`, subtracted
    // from y in place and added into `model`. Returns the amplitude. Over a full turn the harmonics are
    // near-orthogonal, so fitting them one after another gives the joint answer without a matrix solve.
    double RemoveHarmonic(std::vector<double> &y, std::vector<double> &model,
                          const std::vector<uint8_t> &use, int k) {
        const int n = static_cast<int>(y.size());
        double scc = 0, sss = 0, scs = 0, syc = 0, sys = 0;
        for (int f = 0; f < n; ++f) {
            if (!use[f]) continue;
            const double t = 2.0 * PI * k * f / n, c = std::cos(t), s = std::sin(t);
            scc += c * c; sss += s * s; scs += c * s; syc += y[f] * c; sys += y[f] * s;
        }
        const double det = scc * sss - scs * scs;
        if (!(std::fabs(det) > 1e-12))
            return 0.0;
        const double a = (syc * sss - sys * scs) / det, b = (sys * scc - syc * scs) / det;
        for (int f = 0; f < n; ++f) {
            const double t = 2.0 * PI * k * f / n, fit = a * std::cos(t) + b * std::sin(t);
            y[f] -= fit;
            model[f] += fit;
        }
        return std::hypot(a, b);
    }
}

void RotationScaleMerge::MeasureSweepQuality(const std::vector<uint8_t> &partial_scaled,
                                             const std::vector<double> &cc,
                                             const std::vector<int64_t> &cc_n) {
    sweep_quality = SweepQuality{};
    const auto gon = x.GetGoniometer();
    const double osc_deg = gon ? std::fabs(gon->GetIncrement_deg()) : 0.0;
    if (n_frames < 2 || !(osc_deg > 1e-6))
        return;

    // Run gauges. Only the ratio to the run matters - the absolute scale is degenerate with the merge's.
    // The scale's gauge is the precision-weighted typical frame (TypicalFrameScale), not the median
    // frame: on a sweep that spent most of its turn out of the beam the median frame IS a dead one,
    // and every stretch then reads as typical (measured: a run whose good frames sat at 1.3-1.7 and
    // whose median was 0.21 reported its dead stretch at "scale 0.24"). The CC channel keeps its
    // median - a correlation is not a scale, and dead frames carry no CC to drag it with.
    std::vector<double> cc_fitted;
    std::vector<int64_t> n_obs(n_frames, 0);
    int n_scaled = 0;
    for (int f = 0; f < n_frames; ++f) {
        if (partial_scaled[f] && std::isfinite(g_partial[f]) && g_partial[f] > 0.0) {
            n_obs[f] = frame_count[f];
            ++n_scaled;
        }
        if (cc_n[f] >= MIN_REFLECTIONS_FOR_IMAGE_CC && std::isfinite(cc[f]))
            cc_fitted.push_back(cc[f]);
    }
    if (n_scaled < SWEEP_MIN_SCALED_FRAMES)
        return;
    auto median_of = [](std::vector<double> &v) {
        const size_t mid = v.size() / 2;
        std::nth_element(v.begin(), v.begin() + mid, v.end());
        return v[mid];
    };
    const double g_typ = TypicalFrameScale(g_partial, n_obs);
    const double cc_typ = cc_fitted.empty() ? 0.0 : median_of(cc_fitted);

    // The two channels. The scale is the sample side alone: DivideOutIncidentFlux took the beam out of the
    // observations before G was ever fitted, so what is left in G is the crystal - volume in the beam,
    // absorption, or damage. A frame that got no scale contributed nothing and reads 0 in both channels.
    // Without a per-frame CC the protection against reporting a merely attenuated stretch is gone, so
    // leave that channel at 1 and report nothing rather than report it on the scale alone.
    const bool have_cc = cc_typ > 0.0;
    // Members, not locals: the disposition ledger re-reads them once delta-CC1/2 has split the ranges.
    std::vector<double> &scale = sweep_scale, &quality = sweep_cc;
    scale.assign(n_frames, 0.0);
    quality.assign(n_frames, have_cc ? 0.0 : 1.0);
    for (int f = 0; f < n_frames; ++f) {
        if (partial_scaled[f] && std::isfinite(g_partial[f]) && g_partial[f] > 0.0)
            scale[f] = g_partial[f] / g_typ;
        if (have_cc && cc_n[f] >= MIN_REFLECTIONS_FOR_IMAGE_CC && std::isfinite(cc[f]))
            quality[f] = cc[f] / cc_typ;
    }
    // A stretch taken out (TakenOut) reads as it did in the merge that removed it.
    for (int f = 0; f < static_cast<int>(taken_out.frames.size()); ++f)
        if (taken_out.frames[f]) {
            scale[f] = taken_out.scale[f];
            quality[f] = taken_out.cc[f];
        }

    sweep_quality.measured = true;
    sweep_quality.sweep_deg = static_cast<float>(n_frames * osc_deg);
    {   // How much the beam itself moved, for scale: this is the part already divided out of the above.
        // 5th to 95th percentile, not min to max - a single frame whose background was measured off a
        // handful of reflections would otherwise set a headline number.
        std::vector<double> flux;
        for (int f = 0; f < n_frames; ++f)
            if (frame_flux[f] > 0.0) flux.push_back(frame_flux[f]);
        if (flux.size() >= 20) {
            std::sort(flux.begin(), flux.end());
            const double lo = flux[flux.size() / 20], hi = flux[flux.size() - 1 - flux.size() / 20];
            if (lo > 0.0) sweep_quality.flux_peak_to_trough = static_cast<float>(hi / lo);
        }
    }

    // One cycle of modulation per revolution. A crystal off the rotation axis leaves the illuminated
    // volume once per turn; the crystal's own shape absorbs on a 180 deg period, so the fundamental is
    // what separates the two - Evans (Acta Cryst. D62 (2006) 72-82) notes that illuminated volume and
    // absorption are otherwise indistinguishable. Fitted on the log scale after a linear trend has taken
    // the dose out, and only over a sweep long enough to have seen the crystal come back.
    //
    // This one test runs on the TOTAL scale, flux and all, unlike everything else here. The flux proxy is
    // the mean background, and a crystal drifting out of the illuminated volume takes its own diffuse and
    // solvent scattering with it, so dividing that out removes part of the very modulation being looked
    // for. The beam, on the other hand, cannot be periodic in the goniometer angle - it does not know
    // where the goniometer is - so a once-per-turn component of the background belongs to the sample.
    bool modulated = false;
    int trough = 0, mod_first = 0, mod_last = -1;
    if (sweep_quality.sweep_deg >= SWEEP_FULL_TURN_DEG) {
        std::vector<uint8_t> use(n_frames, 0);
        std::vector<double> y(n_frames, 0.0), model(n_frames, 0.0);
        double sw = 0, sf = 0, sy = 0, sff = 0, sfy = 0;
        for (int f = 0; f < n_frames; ++f) {
            if (!(scale[f] > 0.0) || !(frame_flux[f] > 0.0)) continue;
            use[f] = 1;
            y[f] = std::log(scale[f] * frame_flux[f]);
            sw += 1; sf += f; sy += y[f]; sff += double(f) * f; sfy += double(f) * y[f];
        }
        const double det = sw * sff - sf * sf;
        const double slope = det > 0.0 ? (sw * sfy - sf * sy) / det : 0.0;
        const double icept = sw > 0.0 ? (sy - slope * sf) / sw : 0.0;
        double ss_tot = 0.0, ss_lin = 0.0;
        const double mean_y = sw > 0.0 ? sy / sw : 0.0;
        for (int f = 0; f < n_frames; ++f) {
            model[f] = icept + slope * f;
            if (!use[f]) continue;
            ss_tot += (y[f] - mean_y) * (y[f] - mean_y);
            y[f] -= model[f];
            ss_lin += y[f] * y[f];
        }
        const double amp1 = RemoveHarmonic(y, model, use, 1);
        double ss_h1 = 0.0;
        for (int f = 0; f < n_frames; ++f) if (use[f]) ss_h1 += y[f] * y[f];
        const double amp2 = RemoveHarmonic(y, model, use, 2);
        const double r2_gain = ss_tot > 0.0 ? (ss_lin - ss_h1) / ss_tot : 0.0;
        const double depth = std::exp(2.0 * amp1);
        // model now holds trend + both harmonics; the fundamental's trough is where the crystal is worst.
        int peak = 0;
        for (int f = 1; f < n_frames; ++f) {
            if (model[f] < model[trough]) trough = f;
            if (model[f] > model[peak]) peak = f;
        }
        const auto qm = RunningMedian(quality, std::max(3, static_cast<int>(std::lround(SWEEP_WINDOW_DEG / osc_deg))),
                                      data_first, data_last);
        // A modulation is a dimming, not a disappearance: the crystal has to be measurably worse at the
        // trough than at the peak, and still delivering data there. A sweep whose trough is simply dead
        // is a sweep with a dead arc, and is reported as one.
        modulated = r2_gain >= SWEEP_HARMONIC_R2 && amp1 >= SWEEP_HARMONIC_RATIO * amp2
                    && depth >= SWEEP_HARMONIC_DEPTH && qm[peak] > 0.0 && qm[trough] > 0.0
                    && qm[trough] < SWEEP_HARMONIC_CC_DIP * qm[peak];
        if (modulated) {
            sweep_quality.modulation_peak_to_trough = static_cast<float>(depth);
            // Report the bottom quarter of the modulation around its trough: the part of the turn where
            // the loss is worst, not the whole half-cycle that is merely below average.
            const double lim = model[trough] + 0.25 * (model[peak] - model[trough]);
            mod_first = mod_last = trough;
            while (mod_first > 0 && model[mod_first - 1] < lim) --mod_first;
            while (mod_last + 1 < n_frames && model[mod_last + 1] < lim) ++mod_last;
            sweep_quality.ranges.push_back({mod_first, mod_last, SweepQualityReason::LossOfCentring});
        }
    }

    // Contiguous stretches where BOTH channels are down. Gaps shorter than the minimum range are closed:
    // a stretch interrupted by a few good frames is one event, not two.
    const int window = std::max(3, static_cast<int>(std::lround(SWEEP_WINDOW_DEG / osc_deg)));
    const int min_len = std::max(1, static_cast<int>(std::lround(SWEEP_MIN_RANGE_DEG / osc_deg)));
    const auto sm = RunningMedian(scale, window, data_first, data_last);
    const auto qm = RunningMedian(quality, window, data_first, data_last);
    std::vector<std::pair<int, int>> found;
    for (int f = data_first; f <= data_last; ++f) {
        if (!(sm[f] < SWEEP_SCALE_FRACTION && qm[f] < SWEEP_CC_FRACTION)) continue;
        if (!found.empty() && f - found.back().second - 1 <= min_len) found.back().second = f;
        else found.emplace_back(f, f);
    }

    for (const auto &[first, last] : found) {
        if (last - first + 1 < min_len)
            continue;
        // The modulation trough, if there is one, is already reported; do not report it twice.
        if (first <= mod_last && mod_first <= last)
            continue;
        sweep_quality.ranges.push_back({first, last, SweepQualityReason::WeakDiffraction});
    }
    std::stable_sort(sweep_quality.ranges.begin(), sweep_quality.ranges.end(),
                     [](const SweepQualityRange &a, const SweepQualityRange &b) { return a.first_image < b.first_image; });

    FillSweepRanges(/*assign_reasons=*/true);
}

// Fill in each range's numbers, and (on the first pass) say what it is. The order is from the most
// specific evidence to the least: nothing recorded at all; then a decay that had already set in before
// the range and runs to the end of the sweep; then the once-per-revolution modulation; then whether
// frames were lost or only intensity. What is left is a loss of diffracting power whose cause these
// data do not fix.
void RotationScaleMerge::FillSweepRanges(bool assign_reasons) {
    const std::vector<double> &scale = sweep_scale, &quality = sweep_cc;
    const auto gon = x.GetGoniometer();
    const double osc_deg = gon ? std::fabs(gon->GetIncrement_deg()) : 0.0;
    const int min_len = std::max(1, static_cast<int>(std::lround(SWEEP_MIN_RANGE_DEG / osc_deg)));
    double run_scaled = 0.0;
    for (int f = 0; f < n_frames; ++f) run_scaled += scale[f] > 0.0 ? 1.0 : 0.0;
    run_scaled /= n_frames;

    for (auto &r : sweep_quality.ranges) {
        const int n_in = r.last_image - r.first_image + 1;
        double sum_s = 0, sum_q = 0, n_ok = 0, sum_b = 0, n_b = 0;
        for (int f = r.first_image; f <= r.last_image; ++f) {
            sum_s += scale[f];
            sum_q += quality[f];
            n_ok += scale[f] > 0.0 ? 1.0 : 0.0;
            if (!rad_damage_b_batch.empty() && rad_damage_batch_deg > 0.0) {
                const int c = std::min<int>(rad_damage_b_batch.size() - 1,
                                            static_cast<int>(f * osc_deg / rad_damage_batch_deg));
                if (std::isfinite(rad_damage_b_batch[c])) { sum_b += rad_damage_b_batch[c]; n_b += 1; }
            }
        }
        r.rotation_deg = static_cast<float>(n_in * osc_deg);
        r.mean_relative_scale = static_cast<float>(sum_s / n_in);
        r.mean_relative_cc = static_cast<float>(sum_q / n_in);
        r.indexed_fraction = static_cast<float>(n_ok / n_in);
        r.severity = static_cast<float>(std::clamp(1.0 - sum_s / n_in, 0.0, 1.0));
        r.relative_b = n_b > 0 ? static_cast<float>(sum_b / n_b) : NAN;
        if (!assign_reasons || r.reason == SweepQualityReason::LossOfCentring)
            continue;
        // Radiation damage is progressive: the per-frame CC has to have been falling BEFORE the range,
        // and the range has to run to the end of the sweep. A crystal that simply leaves the beam at the
        // end fails the first test, and a crystal that recovers fails the second.
        bool decayed = false;
        if (r.last_image >= n_frames - std::max(1, min_len / 2) && r.first_image > n_frames / 5) {
            const int k = std::max(1, r.first_image / 10);
            double first_tenth = 0, last_tenth = 0;
            for (int f = 0; f < k; ++f) first_tenth += quality[f];
            for (int f = r.first_image - k; f < r.first_image; ++f) last_tenth += quality[f];
            decayed = first_tenth > 0.0 && last_tenth < SWEEP_DECAY_CC_FRACTION * first_tenth;
        }
        if (r.indexed_fraction < SWEEP_DEAD_FRACTION)
            r.reason = SweepQualityReason::NoDiffraction;
        else if (decayed)
            r.reason = SweepQualityReason::RadiationDamage;
        else if (r.indexed_fraction < SWEEP_LOST_FRACTION * run_scaled)
            r.reason = SweepQualityReason::CrystalOutOfBeam;
        else
            r.reason = SweepQualityReason::WeakDiffraction;
    }
}

namespace {
    // --- delta-CC1/2 (MeasureBatchDeltaCCHalf) ---
    constexpr double DELTA_CC_SIGMA = 3.0;            // how far below the run's own batches, and below zero
    constexpr double DELTA_CC_MAX_REJECTED = 0.25;    // ... and never more than this fraction of the sweep
    constexpr int    DELTA_CC_MIN_REFLECTIONS = 50;   // fewer than this and the pair of CC1/2 means nothing
    constexpr int    DELTA_CC_MIN_NULL_BATCHES = 8;   // fewer measured batches than this and there is no null
    // A stretch the per-image channels flagged, taken whole (the end of MeasureBatchDeltaCCHalf):
    constexpr double DELTA_CC_MIN_HARM = 0.01;        // the least cost in CC1/2 that is worth removing
    constexpr int    DELTA_CC_MIN_HEALTHY_BATCHES = 3; // fewer unflagged batches than this and there is no null

    // Median, and the median absolute deviation scaled to a standard deviation. Both destroy the order
    // of `v`, which no caller needs.
    double MedianOf(std::vector<double> &v) {
        const size_t mid = v.size() / 2;
        std::nth_element(v.begin(), v.begin() + mid, v.end());
        return v[mid];
    }

    // CC1/2 in the sigma-tau form (Assmann, Brehm & Diederichs (2016) J. Appl. Cryst. 49, 1021-1028):
    // the variance of the unique reflections' mean intensities against the error variance of a half
    // dataset's mean, accumulated one reflection at a time. No half-set split, so no random numbers -
    // the same answer every run, and more precise than the split estimate.
    //
    // Each reflection enters with the information it carries: the precision its observations would
    // have at the run's typical frame scale over the precision they have (the same per-frame factor
    // as the CC1/2 weight, CCHalfFrameFactors), so a reflection measured only on frames the crystal
    // barely diffracted on, whose scaled-up noise would otherwise flood the mean error variance of
    // every mixed reflection, counts for what it knows. Unweighted, a dead stretch read as harm
    // (-0.15 on a sweep 60% out of the beam) and was convicted up to the cap; weighted, it costs
    // about nothing and is left to the ledger, which is what it is - a stretch that adds nothing.
    struct SigmaTau {
        double n = 0, w = 0, sum_mean = 0, sum_mean2 = 0, sum_eps = 0;
        void Add(double mean, double eps, double weight) {
            n += 1; w += weight; sum_mean += weight * mean; sum_mean2 += weight * mean * mean;
            sum_eps += weight * eps;
        }
        [[nodiscard]] double CC() const {
            if (n < 4 || !(w > 0.0)) return NAN;
            const double var_y = (sum_mean2 - sum_mean * sum_mean / w) / w * n / (n - 1);
            const double eps = sum_eps / w;
            return var_y + eps / 2 > 0.0 ? (var_y - eps / 2) / (var_y + eps / 2) : NAN;
        }
    };

    // A reflection's mean intensity and the error variance of a half dataset's mean of it, from the
    // OBSERVED scatter of its own observations. Observed, and not the error model's sigmas, on purpose:
    // a batch of garbage claims the same sigmas as a good one, so an error-model estimate would read a
    // batch that adds noise as a batch that adds precision, and the sign of the test would invert.
    void ReflectionMoments(int n, double s1, double s2, double &mean, double &eps) {
        mean = s1 / n;
        eps = 2.0 * std::max(0.0, (s2 - s1 * s1 / n) / (n - 1)) / n;
    }
}

// The frames one rocking event spans, as the combine cuts them - the same raw-hkl runs, in the same
// image order, bridged by the same max_frame_gap - taken as the median over the run's events. It is
// the finest stretch of the sweep this file is allowed to speak about: the partials of one event are
// welded into a single full, so two frames closer together than this are not separable observations.
int RotationScaleMerge::RockingEventFrames(int64_t *n_events) const {
    if (partials_released) {
        if (n_events) *n_events = rocking_events_at_ingest;
        return rocking_event_frames_at_ingest;
    }
    return RockingEventFramesOver(
            [&](int i) {
                const PartialObs &o = partials[i];
                return std::isfinite(o.corr) && o.corr > 0.0f && std::isfinite(o.r->I)
                       && std::isfinite(o.r->sigma) && o.r->sigma > 0.0f;
            },
            [&](int i) { return partials[i].r->image_number; }, n_events);
}

template <class UsableFn, class ImgFn>
int RotationScaleMerge::RockingEventFramesOver(UsableFn usable, ImgFn img, int64_t *n_events) const {
    // Blocks of runs on all threads, each counting into a histogram of its own. The counts are
    // integers, so the blocks add up to the serial histogram whatever the split.
    constexpr int RUNS_PER_BLOCK = 16384;
    const int n_run = static_cast<int>(rawrun_start.size());
    const int n_block = (n_run + RUNS_PER_BLOCK - 1) / RUNS_PER_BLOCK;
    std::vector<std::vector<int>> block_hist(n_block, std::vector<int>(n_frames + 2, 0));
    ParallelFor(n_block, nthreads, [&](int b) {
        std::vector<int> &hist = block_hist[b];
        std::vector<float> im;
        for (int r = b * RUNS_PER_BLOCK; r < std::min(n_run, (b + 1) * RUNS_PER_BLOCK); ++r) {
            const int lo = rawrun_start[r], hi = lo + rawrun_count[r];
            im.clear();
            for (int p = lo; p < hi; ++p) {
                const int i = perm[p];
                if (usable(i))
                    im.push_back(img(i));
            }
            for (size_t i = 0; i < im.size();) {
                size_t k = i + 1;
                float last = im[i];
                while (k < im.size() && im[k] - last <= max_frame_gap) { last = im[k]; ++k; }
                const int span = static_cast<int>(std::lround(last) - std::lround(im[i])) + 1;
                ++hist[std::min(span, n_frames + 1)];
                i = k;
            }
        }
    });
    std::vector<int32_t> hist(n_frames + 2, 0);
    for (const auto &h : block_hist)
        for (int w = 0; w < n_frames + 2; ++w)
            hist[w] += h[w];
    return MedianEventSpan(hist, n_events);
}

int RotationScaleMerge::MedianEventSpan(const std::vector<int32_t> &hist, int64_t *n_events) const {
    int n_event = 0;   // every event lands in exactly one bin
    for (const int32_t h : hist)
        n_event += h;
    if (n_events) *n_events = n_event;
    int acc = 0;
    for (int w = 1; w <= n_frames + 1; ++w)
        if ((acc += hist[w]) * 2 >= n_event)
            return w;
    return 1;
}

// What keeping each batch of the sweep costs the merged intensities, and the frames that cost too much.
//
// delta-CC1/2 of a group of images is the overall CC1/2 with the group minus the CC1/2 without it,
// evaluated over the reflections the group touches (Assmann, Brehm & Diederichs (2016) J. Appl. Cryst.
// 49, 1021-1028; Assmann, Wang & Diederichs (2020) Acta Cryst. D76, 636-652 - XDSCC12). Negative means
// keeping the group makes the merged data worse. It is the only instrument here that measures harm to
// the quantity the run actually ships, which is why it, and nothing else, decides exclusions: the
// channels that DETECT and NAME a bad stretch (the per-image scale, the per-image CC, the
// once-per-revolution harmonic, the relative-B curve) cannot say whether removing it pays. What a
// rejected range MEANS is never in this number; docs/RUGNUX_REPORT.md says what it cannot do.
//
// It runs LAST, on the corrected fulls, so it tests data the per-frame scale, the decay slope and the
// per-batch relative-B have already downgraded - a trend the model has removed must not be rejected a
// second time as if it were still there.
//
// Three properties of the statistic set the rest of the design, and all three are the authors':
//  * its standard error goes as 1/sqrt(n_refl), so a single 0.1 deg frame is a plot and not a verdict.
//    The decision is therefore taken at the batch the scaling model already forms (MONITOR_BATCH_DEG),
//    and at the batch doubled, and doubled again - a defect much longer than a batch is invisible one
//    batch at a time. Only WHERE the harm lies is settled finely, by sliding the range's edges with the
//    whole stretch re-measured at each position, never by shrinking the interval under test.
//  * it is an influence, not a weight: there is no principled map from a delta-CC1/2 to a
//    per-observation variance, and inventing one would double-count with the sigmas. So it can only
//    cut, and it is softened by ordering (above), by significance and by small steps.
//  * never remove a group whose delta-CC1/2 is positive or near zero - "these may just be weak, and
//    rejection without good reason may ultimately reduce the completeness". Removing one range per
//    cycle and re-forming the reference in between is the authors' loop.
void RotationScaleMerge::MeasureBatchDeltaCCHalf(int n_groups) {
    frame_rejected.assign(n_frames, 0);
    for (int f = 0; f < static_cast<int>(taken_out.frames.size()); ++f)
        frame_rejected[f] = taken_out.frames[f];
    removed_stretch_cost.clear();
    sweep_quality.delta_cc_half_batch.clear();
    sweep_quality.delta_cc_half_batch_deg = 0.0f;
    const auto gon = x.GetGoniometer();
    const double osc_deg = gon ? std::fabs(gon->GetIncrement_deg()) : 0.0;
    const int n_full = static_cast<int>(fulls.size());
    if (!(osc_deg > 1e-6) || n_full == 0 || n_groups <= 0)
        return;
    const int per_batch = std::max(1, static_cast<int>(std::lround(MONITOR_BATCH_DEG / osc_deg)));
    const int n_batch = (n_frames + per_batch - 1) / per_batch;
    if (n_batch < 3)   // with one or two batches "the rest of the run" is not a reference
        return;

    // The observations, once: scaled intensity, ASU group (-1 = not in this merge, the same test the
    // merge itself applies), and the frame order that makes any frame range a contiguous span.
    std::vector<double> obs_I(n_full), obs_info(n_full);
    std::vector<int32_t> obs_group(n_full), obs_frame(n_full), fstart(n_frames + 1, 0);
    // The three fields everything below reads, taken out of the eighty-byte records once and on all
    // threads; the walks after this one read only these. A usable full always has a group, so
    // obs_group >= 0 is UsableFull.
    ParallelChunks(n_full, ThreadsForWork(fulls.size(), nthreads), [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i) {
            const Obs &o = fulls[i];
            obs_I[i] = o.I * o.corr;
            obs_group[i] = UsableFull(o) ? o.group : -1;
            obs_frame[i] = o.frame;
        }
    });
    std::vector<int64_t> n_obs_frame(n_frames, 0);
    for (int i = 0; i < n_full; ++i)
        if (obs_group[i] >= 0) {
            ++n_obs_frame[obs_frame[i]];
            ++fstart[obs_frame[i] + 1];
        }
    const std::vector<double> frame_factor = CCHalfFrameFactors(frame_scale_fulls, n_obs_frame);
    ParallelChunks(n_full, ThreadsForWork(fulls.size(), nthreads), [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i)
            // the information the observation carries, <= 1 (the cc_weight factor; internal, not reported)
            obs_info[i] = 1.0 / frame_factor[obs_frame[i]];
    });
    for (int f = 0; f < n_frames; ++f) fstart[f + 1] += fstart[f];
    // The usable observations once more, in frame order and with the three fields a measurement reads
    // side by side, so that measuring a frame range is one walk through contiguous memory.
    struct FrameObs {
        int32_t group;
        double I, info;
    };
    std::vector<FrameObs> by_frame(fstart[n_frames]);
    {
        std::vector<int32_t> fill(fstart.begin(), fstart.end() - 1);
        for (int i = 0; i < n_full; ++i)
            if (obs_group[i] >= 0)
                by_frame[fill[obs_frame[i]]++] = {obs_group[i], obs_I[i], obs_info[i]};
    }

    // Per-reflection totals over the frames still in, and the per-reflection contribution of one frame
    // range - which is all a leave-one-out needs, because a count, a sum and a sum of squares subtract.
    // The contribution is scratch of the measurement; one set per worker measuring side by side. The
    // four sums of a reflection sit together, so reaching a reflection touches one cache line, not four.
    struct Sums {
        int32_t n = 0;
        double s1 = 0.0, s2 = 0.0, w = 0.0;
    };
    std::vector<Sums> tot(n_groups);
    struct RangeScratch {
        std::vector<Sums> d;
        std::vector<int32_t> touched;
    };
    // A worker's scratch is as long as the merge, so it is made on first use, by the worker: the
    // workers a measurement does not need cost nothing, and the ones it does zero theirs side by side.
    const int n_workers = static_cast<int>(std::clamp<size_t>(std::min<size_t>(nthreads, n_batch), 1, 16));
    std::vector<RangeScratch> scratch(n_workers);
    auto scratch_of = [&](int t) -> RangeScratch & {
        if (scratch[t].d.empty()) scratch[t].d.assign(n_groups, Sums{});
        return scratch[t];
    };
    // Each worker takes a range of the reflections and walks every observation for them, so a
    // reflection's sums are added in observation order whatever the split: the one serial sum.
    auto build_totals = [&]() {
        ParallelChunks(n_groups, nthreads, [&](int g0, int g1) {
            std::fill(tot.begin() + g0, tot.begin() + g1, Sums{});
            for (int i = 0; i < n_full; ++i) {
                const int g = obs_group[i];
                if (g < g0 || g >= g1 || frame_rejected[obs_frame[i]]) continue;
                Sums &t = tot[g];
                t.n += 1; t.s1 += obs_I[i]; t.s2 += obs_I[i] * obs_I[i];
                t.w += obs_info[i];
            }
        });
    };

    // delta-CC1/2 of the frames [f0, f1]. delta_cc is the difference in CC units, which is what a user
    // reads; delta_z is the same difference after the Fisher transformation (eq. 6), which is what the
    // decision is taken on - so that one standard error means the same thing at CC 0.01 and at 0.99.
    // se_z is the standard error of a SINGLE CC1/2 on that many reflections, and `se` is that same
    // standard error carried back into CC units so the reported pair share a unit. Single, not of the
    // difference: the two CC1/2 share most of their data and their difference is the more precise of
    // the two, so the test errs toward refusing to decide - which at low multiplicity is what is wanted.
    struct RangeDelta {
        bool ok = false;
        double delta_cc = 0.0, delta_z = 0.0, se = 0.0, se_z = 0.0;
    };
    // Every reflection at weight 1 instead of the information it carries: the plain CC1/2 (see below).
    bool unit_weight = false;
    // Add the frames [f0, f1] still in to a range's contribution. Frame by frame in frame order, so a
    // longer range that starts on the same frame is the shorter one carried on: the same sums, added
    // in the same order.
    auto accumulate = [&](RangeScratch &sc, int f0, int f1) {
        for (int f = f0; f <= f1; ++f) {
            if (frame_rejected[f]) continue;
            for (int j = fstart[f]; j < fstart[f + 1]; ++j) {
                const FrameObs &o = by_frame[j];
                Sums &d = sc.d[o.group];
                if (d.n == 0) sc.touched.push_back(o.group);
                d.n += 1; d.s1 += o.I; d.s2 += o.I * o.I;
                d.w += o.info;
            }
        }
    };
    auto clear = [&](RangeScratch &sc) {
        for (int g : sc.touched) sc.d[g] = Sums{};
        sc.touched.clear();
    };
    // delta-CC1/2 of the range whose contribution `sc` holds.
    auto evaluate = [&](const RangeScratch &sc) -> RangeDelta {
        // Only reflections that are still measurable WITHOUT the range count, which is eq. 5's own
        // restriction and carries the completeness guard with it: a range holding the only observations
        // of the reflections it touches contributes to neither CC1/2, reads ~0, and is never rejected.
        SigmaTau with, without;
        for (int g : sc.touched) {
            const Sums &t = tot[g], &d = sc.d[g];
            const int n_without = t.n - d.n;
            if (t.n >= 2 && n_without >= 2) {
                double mean, eps;
                ReflectionMoments(t.n, t.s1, t.s2, mean, eps);
                with.Add(mean, eps, unit_weight ? 1.0 : t.w / t.n);
                ReflectionMoments(n_without, t.s1 - d.s1, t.s2 - d.s2, mean, eps);
                without.Add(mean, eps, unit_weight ? 1.0 : (t.w - d.w) / n_without);
            }
        }
        const double cc_with = with.CC(), cc_without = without.CC();
        RangeDelta r;
        if (with.n < DELTA_CC_MIN_REFLECTIONS || !std::isfinite(cc_with) || !std::isfinite(cc_without))
            return r;
        auto fisher = [](double cc) { return std::atanh(std::clamp(cc, -0.999999, 0.999999)); };
        r.ok = true;
        r.delta_cc = cc_with - cc_without;
        r.delta_z = fisher(cc_with) - fisher(cc_without);
        r.se_z = 1.0 / std::sqrt(with.n - 3);
        r.se = (1.0 - cc_with * cc_with) * r.se_z;
        return r;
    };
    auto measure = [&](int f0, int f1) {
        RangeScratch &sc = scratch_of(0);
        accumulate(sc, f0, f1);
        const RangeDelta r = evaluate(sc);
        clear(sc);
        return r;
    };
    // Every range in `ranges`, side by side. Ranges that start on the same frame are one chain, measured
    // shortest first, each carrying on the contribution of the one before - every measurement is still
    // the serial sum it always was, and the frames the ranges share are walked once.
    auto measure_all = [&](const std::vector<std::pair<int, int>> &ranges) {
        std::vector<size_t> sorted(ranges.size());
        std::iota(sorted.begin(), sorted.end(), 0);
        std::sort(sorted.begin(), sorted.end(), [&](size_t a, size_t b) { return ranges[a] < ranges[b]; });
        std::vector<size_t> chain_start;   // into `sorted`, and one past the last chain
        for (size_t k = 0; k < sorted.size(); ++k)
            if (k == 0 || ranges[sorted[k]].first != ranges[sorted[k - 1]].first)
                chain_start.push_back(k);
        chain_start.push_back(sorted.size());
        const int n_chain = static_cast<int>(chain_start.size()) - 1;

        std::vector<RangeDelta> out(ranges.size());
        std::atomic<int> next_chain{0};
        parallel_detail::RunTasks(std::min(n_workers, n_chain), [&](int t) {
            RangeScratch &sc = scratch_of(t);
            for (int c = next_chain++; c < n_chain; c = next_chain++) {
                int added_to = ranges[sorted[chain_start[c]]].first - 1;
                for (size_t k = chain_start[c]; k < chain_start[c + 1]; ++k) {
                    const int f1 = ranges[sorted[k]].second;
                    accumulate(sc, added_to + 1, f1);
                    added_to = f1;
                    out[sorted[k]] = evaluate(sc);
                }
                clear(sc);
            }
        });
        return out;
    };
    auto batch_first = [&](int b) { return b * per_batch; };
    auto batch_last = [&](int b) { return std::min(n_frames, (b + 1) * per_batch) - 1; };

    // What is offered to the verdict: the grid of batches, then the same grid at twice the width, and
    // twice again, up to the widest stretch that may be removed at all.
    //
    // A batch on its own cannot see a defect much longer than itself, and it is not a matter of
    // precision: each batch inside such a defect is judged against a reference that still holds the
    // REST OF THE DEFECT, so the contrast is diluted by exactly the thing being looked for. Measured,
    // on a 136.8 deg collapse - every batch across it reads between -0.001 and -0.008 against the run's
    // own floor of -0.0148, nothing is ever proposed, while the stretch taken whole reads -0.0352 at 59
    // standard errors. Nor can sliding the edges rescue it: there is no conviction to slide. Doubling
    // the width until the defect fits inside one candidate is what carries that number to the verdict,
    // and every width here is the batch's own, doubled - there is none for anyone to pick.
    //
    // A wider candidate is not a weaker test. Removing more of a healthy run raises the error variance
    // of every reflection's mean without touching the signal, so a wide clean stretch reads MORE
    // positive than a narrow one, not less; the same floor serves every width, and serves it
    // conservatively. What a wide candidate can do is dilute a narrow defect into the healthy run
    // around it - which is why the narrow widths stay, and why the loop takes the worst candidate of
    // all widths rather than the widest.
    const int max_rejected = static_cast<int>(DELTA_CC_MAX_REJECTED * n_frames);
    const int max_width = std::max(1, max_rejected / per_batch);
    std::vector<std::pair<int, int>> candidates;
    for (int w = 1; w <= max_width; w *= 2)
        for (int b = 0; b < n_batch; b += w)
            candidates.emplace_back(batch_first(b), batch_last(std::min(n_batch, b + w) - 1));

    // The curve as the run stands, before anything is removed. This is the quantification the report
    // carries whether or not a single frame is convicted. The first n_batch candidates are the batches
    // themselves, so the curve is read off the candidates, all measured against the run as it stands.
    build_totals();
    std::vector<RangeDelta> candidate_delta = measure_all(candidates);
    sweep_quality.delta_cc_half_batch.assign(n_batch, NAN);
    sweep_quality.delta_cc_half_batch_deg = static_cast<float>(MONITOR_BATCH_DEG);
    for (int b = 0; b < n_batch; ++b)
        if (candidate_delta[b].ok)
            sweep_quality.delta_cc_half_batch[b] = static_cast<float>(candidate_delta[b].delta_cc);

    // The null the conviction is judged against: this run's OWN batches, measured once on the curve
    // above and then held fixed.
    //
    // The standard error alone cannot decide this. A healthy crystal merges at CC1/2 ~ 0.999, where the
    // Fisher transform turns a harm of 0.001 in CC into several standard errors, and a 10 deg batch
    // carries enough reflections to resolve harm far below anything a user would call harm - so on a
    // clean sweep the significance test alone convicts single frames whose removal moves nothing, which
    // is the authors' "do not remove groups near zero". A batch therefore has to be unlike the REST OF
    // THIS RUN - DELTA_CC_SIGMA robust standard deviations below the median of the run's own per-batch
    // values - before the standard error is even asked whether the harm is resolvable. Held fixed across
    // the removal cycles so that removing one batch cannot make the next look worse than it was, and left
    // at negative infinity (nothing can be convicted) when the run has too few measured batches.
    double null_floor = -std::numeric_limits<double>::infinity();
    {
        std::vector<double> v;
        for (float d : sweep_quality.delta_cc_half_batch)
            if (std::isfinite(d)) v.push_back(d);
        if (static_cast<int>(v.size()) >= DELTA_CC_MIN_NULL_BATCHES) {
            const double median = MedianOf(v);
            for (double &d : v) d = std::fabs(d - median);
            const double mad = MedianOf(v);
            if (mad > 0.0)
                null_floor = median - DELTA_CC_SIGMA * 1.4826 * mad;
        }
    }

    // Slide a convicted batch's edges onto the frames that carry the harm. The batch decides WHETHER
    // to reject; this decides only WHERE, and it does so by MOVING each edge rather than by shrinking
    // the interval under test - the whole stretch is re-measured at every edge position, so the
    // reflection count, and with it the precision, stays that of the stretch. An edge moves outward
    // while the frames it takes in make the stretch more harmful and stops where they stop, so a
    // defect wider than a batch is found whole and is reported where it actually lies rather than at
    // the batch grid. Coarse steps first, then finer, down to a single frame: the finest position that
    // exists, and no step for anyone to set.
    //
    // A stretch is never taken below one rocking event. The partials of one event are welded into the
    // same fulls and a full is carried by the frame of its peak partial, so inside an event there is
    // nothing to tell the frames apart by - a verdict on a single frame is a verdict on its
    // neighbours' data. Locating is fine; deciding is not. Nor above what may be removed at all: the
    // edges are free to move over a surface that is very nearly flat at the outside of a long defect,
    // and there is nothing to be gained by walking them out into a stretch the cap below would then
    // refuse whole.
    const int min_frames = std::max(2, RockingEventFrames());

    // The two per-frame channels, read through the same running medians MeasureSweepQuality segments
    // the ledger on, so that both stages call the same frames bad and a single odd frame decides
    // nothing on its own. A frame at the run's typical scale AND at its typical agreement is a frame
    // nothing measured here says anything is wrong with.
    const int sweep_window = std::max(3, static_cast<int>(std::lround(SWEEP_WINDOW_DEG / osc_deg)));
    const auto scale_median = RunningMedian(sweep_scale, sweep_window, data_first, data_last);
    const auto cc_median = RunningMedian(sweep_cc, sweep_window, data_first, data_last);
    auto normal_frame = [&](int f) {
        return scale_median[f] >= SWEEP_SCALE_FRACTION && cc_median[f] >= SWEEP_CC_FRACTION;
    };

    // `best` is the delta-CC1/2 of [f0, f1] as it stands. The four moves of a step are measured side by
    // side and then taken in order, as if one at a time.
    auto locate = [&](int &f0, int &f1, double best) {
        for (int step = std::max(1, per_batch / 2); step >= 1; step /= 2) {
            bool moved = true;
            while (moved) {
                moved = false;
                std::vector<std::pair<int, int>> moves;
                for (const auto &[t0, t1] : {std::pair{f0 - step, f1}, std::pair{f0 + step, f1},
                                             std::pair{f0, f1 - step}, std::pair{f0, f1 + step}})
                    if (t0 >= 0 && t1 < n_frames && t1 - t0 + 1 >= min_frames && t1 - t0 + 1 <= max_rejected)
                        moves.emplace_back(t0, t1);
                const auto moved_delta = measure_all(moves);
                int b0 = f0, b1 = f1;
                for (size_t i = 0; i < moves.size(); ++i)
                    if (moved_delta[i].ok && moved_delta[i].delta_cc < best) {
                        best = moved_delta[i].delta_cc; b0 = moves[i].first; b1 = moves[i].second; moved = true;
                    }
                f0 = b0; f1 = b1;
            }
        }
    };

    // ... and the per-image channel has to agree before anything is removed. delta-CC1/2 is measured
    // AGAINST the merge, so choosing frames by it and then reporting that the merge improved is
    // circular: taking out whichever frames disagree most raises every agreement statistic whether or
    // not there was anything wrong with them - measured, on a sweep where removing the frames the
    // statistic picks improves everything while removing the same number of frames chosen by POSITION
    // makes everything worse. So a stretch is removed only where the per-frame channels - the scale and
    // the CC to the merge, owing nothing to this statistic - also say its frames are worse than the
    // run's own typical frame, by the same margins MeasureSweepQuality uses to call a stretch bad.
    // delta-CC1/2 then says whether removing it pays, and where its edges are; it is never the only
    // evidence that something is wrong.
    //
    // Frame by frame, and never as an average over the stretch: an average cannot see a healthy arc
    // lying beside a dead one. Measured, on a sweep with two dead arcs half a turn apart - 38 frames at
    // 0.97 of the run's scale and 0.91 of its CC, averaged with the 47 at 0.11 and 0.21 beside them,
    // read 0.52, below the margin, and the 38 came out with the rest; at matched resolution that pair
    // took CC1/2 from 0.80 to -0.14, where removing the healthy 38 on their own left it at 0.90. So the
    // edges are first pulled in off any frame the channels call normal, and what is left is removed
    // only if it holds no such frame at all: a stretch that cannot be taken without healthy frames has
    // more than one thing in it, and refusing it is the honest answer.
    auto trim_to_defect = [&](int &f0, int &f1) {
        while (f0 <= f1 && normal_frame(f0)) ++f0;
        while (f1 >= f0 && normal_frame(f1)) --f1;
    };
    auto corroborated = [&](int f0, int f1) {
        for (int f = f0; f <= f1; ++f)
            if (normal_frame(f)) return false;
        return true;
    };

    // Remove the worst candidate, re-form the reference, repeat - the authors' loop, so that a
    // candidate is always judged against the run as it now stands rather than against one that still
    // contains the stretches already found to be bad. `candidate_delta` always holds the candidates
    // measured against the run as it now stands: the totals change only where a stretch is removed.
    std::vector<std::pair<double, double>> range_cost;   // (delta_cc, se) of each range as convicted
    std::vector<std::pair<int, int>> rejected_ranges;
    // A stretch taken out (TakenOut) is in the ledger as removed, at the cost it was removed on.
    for (size_t i = 0; i < taken_out.stretches.size(); ++i) {
        rejected_ranges.push_back(taken_out.stretches[i]);
        range_cost.push_back(taken_out.cost[i]);
        sweep_quality.removed_stretches.push_back(taken_out.stretches[i]);
        removed_stretch_cost.push_back(taken_out.cost[i]);
    }
    std::vector<uint8_t> spent(candidates.size(), 0);
    int n_rejected = 0;
    while (true) {
        int worst = -1;
        double worst_z = 0.0;
        for (size_t c = 0; c < candidates.size(); ++c) {
            const RangeDelta &r = candidate_delta[c];
            if (!spent[c] && r.ok && r.delta_z < -DELTA_CC_SIGMA * r.se_z && r.delta_cc < null_floor
                && r.delta_z < worst_z) {
                worst = static_cast<int>(c);
                worst_z = r.delta_z;
            }
        }
        if (worst < 0)
            break;
        int f0 = candidates[worst].first, f1 = candidates[worst].second;
        locate(f0, f1, candidate_delta[worst].delta_cc);
        trim_to_defect(f0, f1);
        // The stretch that was convicted is not the stretch that is removed, so what is left has to
        // carry the verdict on its own.
        RangeDelta conviction;
        if (f1 - f0 + 1 >= min_frames)
            conviction = measure(f0, f1);
        if (!(conviction.ok && conviction.delta_z < -DELTA_CC_SIGMA * conviction.se_z) || !corroborated(f0, f1)) {
            spent[worst] = 1;   // nothing here any other channel can see; look elsewhere
            continue;
        }
        // A stretch that stops short of an end of the sweep by less than one rocking event takes the rest
        // of it, where those frames read as the stretch does: so few frames are below what this statistic
        // can judge on their own, and left in they are the one piece of the defect nothing looks at again.
        if (data_last - f1 < min_frames && corroborated(f1 + 1, data_last)) f1 = std::max(f1, data_last);
        if (f0 - data_first < min_frames && corroborated(data_first, f0 - 1)) f0 = std::min(f0, data_first);
        int n_new = 0;
        for (int f = f0; f <= f1; ++f) n_new += frame_rejected[f] ? 0 : 1;
        if (n_rejected + n_new > max_rejected) {
            logger->Warning("delta-CC1/2 stopped after {} of {} frames: removing the next stretch would "
                           "take out more than {:.0f}% of the sweep, and past that the merge is no "
                           "longer a reference the rest of the run can be judged against",
                           n_rejected, n_frames, 100.0 * DELTA_CC_MAX_REJECTED);
            break;
        }
        if (n_new == 0)   // the stretch landed entirely inside frames already out; nothing left to do
            break;
        rejected_ranges.emplace_back(f0, f1);
        range_cost.emplace_back(conviction.delta_cc, conviction.se);
        for (int f = f0; f <= f1; ++f) frame_rejected[f] = 1;
        n_rejected += n_new;

        build_totals();
        std::vector<std::pair<int, int>> open;
        std::vector<size_t> open_index;
        for (size_t c = 0; c < candidates.size(); ++c)
            if (!spent[c]) {
                open.push_back(candidates[c]);
                open_index.push_back(c);
            }
        const auto open_delta = measure_all(open);
        for (size_t i = 0; i < open.size(); ++i)
            candidate_delta[open_index[i]] = open_delta[i];
    }

    // Then the stretches the per-image channels flagged (the ledger MeasureSweepQuality drew), each taken
    // whole. The loop above cannot remove a stretch that is most of the sweep: its candidates stop at
    // the cap, and its null is the run's own batches, which is meaningless when half of them are the
    // defect - a crystal dead after 40% of a room-temperature sweep, a second crystal or a slipped
    // orientation taking over the second half. Here the evidence that something is wrong is already
    // there, from channels that owe nothing to the merge, and the stretch is known whole, so neither
    // the cap nor the run-wide null is needed:
    //  * the cost is read on the plain CC1/2, every reflection at weight 1 - the statistic the run
    //    reports - and not on the information-weighted one, which by construction cannot see a weak
    //    stretch whose noise reaches the reported CC1/2;
    //  * the null is the batches nothing flags - every frame normal by both channels and still in -
    //    measured the same way, DELTA_CC_SIGMA robust standard deviations below their median; with
    //    fewer than DELTA_CC_MIN_HEALTHY_BATCHES of them there is no null and nothing is removed;
    //  * and the cost has to be at least DELTA_CC_MIN_HARM in CC: on a crystal merging at 0.999 a tail
    //    that costs 0.0002 is many standard errors, and harmless - unless the information-weighted CC1/2
    //    says the same, as significantly: then the merged intensities do not want the stretch either, and
    //    there is nothing its removal could cost. The floor protects a stretch the merge still learns
    //    from, not one whose frames carry nothing but noise (a sample that has left the beam).
    // The worst stretch goes first and the rest are measured again against what is left, as above.
    unit_weight = true;
    double healthy_null = -std::numeric_limits<double>::infinity();
    double healthy_floor = healthy_null;
    {
        std::vector<std::pair<int, int>> healthy;
        for (int b = 0; b < n_batch; ++b) {
            bool normal = true;
            for (int f = batch_first(b); f <= batch_last(b); ++f)
                normal = normal && !frame_rejected[f] && normal_frame(f);
            if (normal) healthy.emplace_back(batch_first(b), batch_last(b));
        }
        std::vector<double> v;
        for (const RangeDelta &h : measure_all(healthy))
            if (h.ok) v.push_back(h.delta_cc);
        if (static_cast<int>(v.size()) >= DELTA_CC_MIN_HEALTHY_BATCHES) {
            const double median = MedianOf(v);
            for (double &d : v) d = std::fabs(d - median);
            healthy_null = median - DELTA_CC_SIGMA * 1.4826 * MedianOf(v);
            healthy_floor = std::min(healthy_null, -DELTA_CC_MIN_HARM);
        }
    }
    // Ledger ranges closer together than one rocking event are one stretch.
    std::vector<std::pair<int, int>> stretches;
    for (const auto &r : sweep_quality.ranges) {
        if (!stretches.empty() && r.first_image - stretches.back().second - 1 < min_frames)
            stretches.back().second = std::max(stretches.back().second, r.last_image);
        else
            stretches.emplace_back(r.first_image, r.last_image);
    }
    flagged_stretches.insert(flagged_stretches.end(), stretches.begin(), stretches.end());
    while (true) {
        // A stretch already wholly out touches no reflection and reads as not measured.
        const std::vector<RangeDelta> stretch_delta = measure_all(stretches);
        unit_weight = false;
        const std::vector<RangeDelta> weighted_delta = measure_all(stretches);
        unit_weight = true;
        for (size_t i = 0; i < stretches.size(); ++i)
            if (stretch_delta[i].ok)
                logger->Debug("delta-CC1/2 flagged stretch {}-{}: plain {:+.4f} +/- {:.4f} (z {:+.1f}), weighted {:+.4f} "
                              "(z {:+.1f}), healthy null {:+.4f}", stretches[i].first, stretches[i].second,
                              stretch_delta[i].delta_cc, stretch_delta[i].se, stretch_delta[i].delta_z / stretch_delta[i].se_z,
                              weighted_delta[i].delta_cc, weighted_delta[i].ok ? weighted_delta[i].delta_z / weighted_delta[i].se_z : 0.0,
                              healthy_null);
        int worst = -1;
        for (size_t i = 0; i < stretches.size(); ++i) {
            const RangeDelta &r = stretch_delta[i], &w = weighted_delta[i];
            const bool weighted_agrees = w.ok && w.delta_z < -DELTA_CC_SIGMA * w.se_z;
            if (r.ok && r.delta_z < -DELTA_CC_SIGMA * r.se_z
                && (r.delta_cc < healthy_floor || (weighted_agrees && r.delta_cc < healthy_null))
                && (worst < 0 || r.delta_z < stretch_delta[worst].delta_z))
                worst = static_cast<int>(i);
        }
        if (worst < 0)
            break;
        const auto [f0, f1] = stretches[worst];
        for (int f = f0; f <= f1; ++f) {
            n_rejected += frame_rejected[f] ? 0 : 1;
            frame_rejected[f] = 1;
        }
        rejected_ranges.emplace_back(f0, f1);
        range_cost.emplace_back(stretch_delta[worst].delta_cc, stretch_delta[worst].se);
        sweep_quality.removed_stretches.emplace_back(f0, f1);
        removed_stretch_cost.emplace_back(stretch_delta[worst].delta_cc, stretch_delta[worst].se);
        logger->Info("delta-CC1/2: frames {}-{}, flagged by the per-image channels, removed whole - keeping "
                     "them lowered the plain CC1/2 by {:.4f} +/- {:.4f}", f0, f1, -stretch_delta[worst].delta_cc,
                     stretch_delta[worst].se);
        build_totals();
    }
    unit_weight = false;

    // The ledger: one range per contiguous stretch of one disposition, with what keeping it costs.
    SplitSweepRanges();
    FillSweepRanges(/*assign_reasons=*/false);
    std::vector<std::pair<int, int>> kept_ranges;
    for (const auto &r : sweep_quality.ranges)
        if (!frame_rejected[r.first_image])
            kept_ranges.emplace_back(r.first_image, r.last_image);
    const auto kept_delta = measure_all(kept_ranges);
    size_t next_kept = 0;
    for (auto &r : sweep_quality.ranges) {
        if (frame_rejected[r.first_image]) {
            // A rejected range is out of the totals now, so what it cost the merge it was measured
            // against is the honest number - taken from the conviction that removed it. Where a ledger
            // range spans more than one conviction, report the worst of them.
            for (size_t i = 0; i < rejected_ranges.size(); ++i)
                if (rejected_ranges[i].first <= r.last_image && r.first_image <= rejected_ranges[i].second
                    && (!std::isfinite(r.delta_cc_half) || range_cost[i].first < r.delta_cc_half)) {
                    r.delta_cc_half = static_cast<float>(range_cost[i].first);
                    r.delta_cc_half_se = static_cast<float>(range_cost[i].second);
                }
        } else if (const RangeDelta &k = kept_delta[next_kept++]; k.ok) {
            r.delta_cc_half = static_cast<float>(k.delta_cc);
            r.delta_cc_half_se = static_cast<float>(k.se);
        }
    }

    if (n_rejected > 0)
        logger->Info("delta-CC1/2: {} of {} frames ({:.1f} deg) removed from the merge over {} stretch(es) "
                    "- keeping them lowered CC1/2 by more than {:.0f} standard errors",
                    n_rejected, n_frames, n_rejected * osc_deg, rejected_ranges.size(), DELTA_CC_SIGMA);
}

// Cut every ledger range at the boundaries of the rejection, and add a range for each rejected stretch
// no ledger range covers - those are the frames that diffract as the run does and whose intensities
// still do not agree with it, which is a finding of its own and not a weak range. Afterwards each range
// is wholly rejected or wholly kept, so one disposition describes it.
void RotationScaleMerge::SplitSweepRanges() {
    std::vector<SweepQualityRange> out;
    std::vector<uint8_t> covered(n_frames, 0);
    for (const auto &r : sweep_quality.ranges) {
        int f = r.first_image;
        while (f <= r.last_image) {
            int last = f;
            while (last + 1 <= r.last_image && frame_rejected[last + 1] == frame_rejected[f]) ++last;
            SweepQualityRange piece = r;
            piece.first_image = f;
            piece.last_image = last;
            out.push_back(piece);
            f = last + 1;
        }
        for (int i = r.first_image; i <= r.last_image; ++i) covered[i] = 1;
    }
    for (int f = 0; f < n_frames; ++f) {
        if (!frame_rejected[f] || covered[f]) continue;
        int last = f;
        while (last + 1 < n_frames && frame_rejected[last + 1] && !covered[last + 1]) ++last;
        out.push_back({f, last, SweepQualityReason::InconsistentWithMerge});
        f = last;
    }
    std::stable_sort(out.begin(), out.end(),
                     [](const SweepQualityRange &a, const SweepQualityRange &b) { return a.first_image < b.first_image; });
    sweep_quality.ranges = std::move(out);
}

// Give every frame and every range its disposition, and count the sweep. A frame is merged if its
// observations reached the merge, rejected if none did - whether delta-CC1/2 took them out, an earlier
// per-frame guard did, or the frame recorded nothing to take out in the first place, all three of which
// are the same thing to a user asking how much of the experiment was useless. Of the merged frames,
// the ones inside a degraded range are downgraded: they are in the merge, carried at the reduced
// weight their own scale and sigmas give them, which is the only honest weight weak data can have.
void RotationScaleMerge::CountSweepDisposition() {
    const auto gon = x.GetGoniometer();
    const double osc_deg = gon ? std::fabs(gon->GetIncrement_deg()) : 0.0;
    auto &sq = sweep_quality;
    sq.frame_disposition.assign(n_frames, static_cast<uint8_t>(FrameDisposition::Merged));
    for (int f = 0; f < n_frames; ++f)
        if (!frame_in_merge[f] || frame_rejected[f])
            sq.frame_disposition[f] = static_cast<uint8_t>(FrameDisposition::Rejected);
    for (auto &r : sq.ranges) {
        bool all_out = true;
        for (int f = r.first_image; f <= r.last_image; ++f)
            if (sq.frame_disposition[f] != static_cast<uint8_t>(FrameDisposition::Rejected)) {
                sq.frame_disposition[f] = static_cast<uint8_t>(FrameDisposition::Downgraded);
                all_out = false;
            }
        // The range's own disposition follows its frames: a range nothing of which reached the merge is
        // rejected however it got that way - delta-CC1/2 took it out, an earlier guard did, or it
        // recorded nothing to take out.
        r.disposition = all_out ? FrameDisposition::Rejected : FrameDisposition::Downgraded;
    }
    sq.frames_merged = sq.frames_downgraded = sq.frames_rejected = 0;
    for (int f = 0; f < n_frames; ++f)
        switch (static_cast<FrameDisposition>(sq.frame_disposition[f])) {
            case FrameDisposition::Merged:     ++sq.frames_merged; break;
            case FrameDisposition::Downgraded: ++sq.frames_downgraded; break;
            case FrameDisposition::Rejected:   ++sq.frames_rejected; break;
        }
    sq.rejected_deg = static_cast<float>(sq.frames_rejected * osc_deg);
}

bool RotationScaleMerge::RefineRelativeB(int n_groups, std::vector<float> &corr) {
    // RefineDecay removes the AVERAGE radiation-damage falloff as a single global relative-B slope, but the
    // relative scattering power drifts NON-monotonically across a run (absorption path as the crystal
    // rotates, slippage, dose bursts, a partly-shadowed wedge). XDS/AIMLESS model this with a per-BATCH
    // relative-B on top of the per-batch scale. Here, on the fulls after RefineDecay: fit the smoothed
    // per-batch relative-B (FitRelativeBCurve) and apply exp(b_batch * s^2). Same anti-overfit posture as
    // RefineDecay - a physical spread floor and a cross-validated held-out gain - but the CV split is by ASU
    // GROUP parity, not frame parity: a per-batch parameter owns whole frames, so it cannot be scored on a
    // held-out FRAME; splitting the equivalents instead tests whether a batch's B generalises to reflections
    // it was not fit on, which is exactly the over-fit risk of a many-parameter model.
    if (fulls.empty() || n_frames <= 0 || relative_b_deg <= 0.0)
        return false;
    const auto gon = x.GetGoniometer();
    const double osc_deg = gon ? std::fabs(gon->GetIncrement_deg()) : 0.0;
    if (!(osc_deg > 1e-6))
        return false;
    const int frames_per_batch = std::max(1, static_cast<int>(std::lround(relative_b_deg / osc_deg)));
    const int n_batch = std::max(1, (n_frames + frames_per_batch - 1) / frames_per_batch);
    if (n_batch < 2)   // a single batch is a global Wilson-B (degenerate with overall scale) - nothing relative
        return false;
    auto s2_of = [](float d) { return d > 0.0f ? 1.0 / (4.0 * static_cast<double>(d) * d) : 0.0; };
    auto usable = [&](int i) {
        const Obs &o = fulls[i];
        return o.group >= 0 && corr[i] > 0.0f && std::isfinite(corr[i]) && (o.d > 0.0f)
               && o.partiality >= min_partiality;
    };
    auto batch_of = [&](const auto &o) { return std::min(n_batch - 1, o.frame / frames_per_batch); };
    // The fields the three curve fits and the three held-out scores below read, pulled out of the fat
    // records once, with the group-ordered copy their per-group references run over (BuildDecayTerms).
    DecayTerms t;
    BuildDecayTerms(n_groups, t, corr);
    const std::vector<double> frame_s2 = FrameMeanS2(t);
    auto b_factor = [&](const auto &o, const std::vector<double> &b) {
        return std::exp(b[batch_of(o)] * (s2_of(o.d) - frame_s2[o.frame]));
    };
    const int nt = static_cast<int>(ThreadsForWork(t.term.size(), nthreads));
    std::vector<double> sw(n_groups), swI(n_groups);
    // Held-out disagreement over the group subset {group&1 == gparity} with `b` applied: the same
    // sigma-INDEPENDENT Rmeas-like metric as RefineDecay (sum|Is-Iref|/sum|Iref|), so a relative-B cannot
    // "win" by reshaping sigma. Reference built from the scored subset (no leakage).
    auto subset_disagreement = [&](int gparity, const std::vector<double> &b) -> double {
        ParallelChunks(n_groups, nt, [&](int glo, int ghi) {
            for (int g = glo; g < ghi; ++g) {
                double s_w = 0.0, s_wI = 0.0;
                if ((g & 1) == gparity)
                    for (int k = t.g_start[g]; k < t.g_start[g + 1]; ++k) {
                        const DecayTerm &o = t.gterm[k];
                        const double f = b_factor(o, b);
                        const double Is = static_cast<double>(o.I) * o.corr * f, sc = static_cast<double>(o.sigma) * o.corr * f;
                        const double w = 1.0 / (sc * sc);
                        s_w += w; s_wI += w * Is;
                    }
                sw[g] = s_w; swI[g] = s_wI;
            }
        });
        double num = 0.0, den = 0.0;
        for (const DecayTerm &o : t.term) {
            if ((o.group & 1) != gparity || sw[o.group] <= 0.0) continue;
            const double Iref = swI[o.group] / sw[o.group];
            const double Is = static_cast<double>(o.I) * o.corr * b_factor(o, b);
            if (!std::isfinite(Iref) || Iref <= 0.0) continue;
            num += std::abs(Is - Iref); den += Iref;
        }
        return den > 0.0 ? num / den : 0.0;
    };

    // A relative-B whose peak-to-peak is below a couple A^2 is negligible; "correcting" it only spreads
    // equivalents (same s^2, different batch) into extra scatter - net harmful, exactly like RefineDecay's
    // sub-floor slope. (RELATIVE_B_MIN_SPREAD ~ DECAY_MIN_DELTA_B.)
    constexpr double RELATIVE_B_MIN_SPREAD = 2.0;   // A^2, minimum peak-to-peak relative-B to engage
    const std::vector<double> b_all = FitRelativeBCurve(t, frame_s2, n_groups, n_batch, frames_per_batch, -1);
    const double bmin = *std::min_element(b_all.begin(), b_all.end());
    const double bmax = *std::max_element(b_all.begin(), b_all.end());
    if (bmax - bmin < RELATIVE_B_MIN_SPREAD) {
        logger->Info("Relative-B: negligible variation ({} batches, peak-to-peak {:.2f} A^2 < {:.1f}, skipped)",
                    n_batch, bmax - bmin, RELATIVE_B_MIN_SPREAD);
        return false;
    }
    // Cross-validate: fit on even ASU groups, score the held-out odd equivalents (and vice-versa). Real
    // per-batch structure generalises across the equivalent split; over-fit per-batch noise does not.
    const std::vector<double> zero(n_batch, 0.0);
    const double base = subset_disagreement(0, zero) + subset_disagreement(1, zero);
    const std::vector<double> b_even = FitRelativeBCurve(t, frame_s2, n_groups, n_batch, frames_per_batch, 0);
    const std::vector<double> b_odd = FitRelativeBCurve(t, frame_s2, n_groups, n_batch, frames_per_batch, 1);
    const double gain = base - (subset_disagreement(1, b_even) + subset_disagreement(0, b_odd));
    if (!(gain > CV_MIN_RELATIVE_GAIN * base)) {
        logger->Info("Relative-B: not cross-validated ({} batches, peak-to-peak {:.2f} A^2, held-out gain {:.1f}%, skipped)",
                    n_batch, bmax - bmin, 100.0 * gain / std::max(base, 1e-30));
        return false;
    }
    ParallelChunks(static_cast<int>(fulls.size()), ThreadsForWork(fulls.size(), nthreads), [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i)
            if (usable(i))
                corr[i] = static_cast<float>(corr[i] * b_factor(fulls[i], b_all));
    });
    logger->Info("Relative-B: {} batches of ~{:.1f} deg, peak-to-peak {:.2f} A^2, held-out gain {:.1f}% (cross-validated)",
                n_batch, relative_b_deg, bmax - bmin, 100.0 * gain / std::max(base, 1e-30));
    return true;
}

void RotationScaleMerge::RefineAbsorption(int n_iter, int n_groups) {
    // Absorption / path-length: a smooth multiplicative factor over the diffracted-beam direction in the
    // goniometer (crystal) frame. Each full's lab diffracted direction (from its predicted detector
    // position, through the detector's own orientation: a swung detector's too) is de-rotated by the spindle into a
    // goniometer-fixed frame, so a fixed crystal-frame direction is sampled at many spindle angles and its
    // cell is over-determined - robust, unlike a raw detector-position x time grid. Negligible at hard
    // X-rays / thin crystals (the factor stays ~1); the point is low-energy data where absorption is large.
    const auto gon_opt = x.GetGoniometer();
    if (!gon_opt.has_value() || fulls.empty())
        return;
    const GoniometerAxis &gon = *gon_opt;
    const DiffractionGeometry geom = x.GetDiffractionGeometry();

    constexpr int NB = 8;
    std::vector<int32_t> cell(fulls.size(), -1);
    // A de-rotation and a normalisation per full, each independent of the others - and a spindle
    // rotation matrix costs a sine and a cosine, which is why this shows up at all.
    ParallelChunks(static_cast<int>(fulls.size()), ThreadsForWork(fulls.size(), nthreads), [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i) {
            const Obs &o = fulls[i];
            if (!std::isfinite(o.px) || !std::isfinite(o.py))
                continue;
            const Coord s1 = geom.LabCoord(o.px, o.py).Normalize();
            // Into the crystal: rugnux turns the crystal by -phi (a lattice reaches an image through
            // GetTransformationAngle(-phi)), so a lab direction goes back to the crystal through +phi.
            // The inverse turned it by -phi more, and the surface followed a frame spinning at twice the
            // rotation instead of the crystal.
            const Coord u = gon.GetTransformationAngle(gon.GetAngle_deg(o.image_number)) * s1;
            const int ix = std::clamp(static_cast<int>((u.x + 1.0f) * 0.5f * NB), 0, NB - 1);
            const int iy = std::clamp(static_cast<int>((u.y + 1.0f) * 0.5f * NB), 0, NB - 1);
            cell[i] = ix * NB + iy;
        }
    });
    ApplyCellSurface(cell, NB * NB, n_iter, n_groups, "Absorption (goniometer-frame 8x8)",
                     /*resolution_gauge=*/false);
}

void RotationScaleMerge::RefineAbsorptionSH(int n_iter, int n_groups) {
    // The same crystal-frame absorption as RefineAbsorption, as a smooth function of the diffracted-beam
    // direction instead of a grid: log A = sum of real spherical harmonics of the de-rotated s1, l = 1..6
    // (48 terms). The incident-beam path is a function of the spindle angle alone and already in the
    // per-frame scale, so only the exit direction is modelled. The 8x8 grid folds the two hemispheres
    // u.z > 0 and u.z < 0 into one cell and its cells are coarse where absorption changes fastest;
    // offline, on long-wavelength sweeps held out by unique reflection, this basis lowered the
    // held-out scatter by 4-8% on six of eleven sets where the grid could not, and did nothing on
    // hard-X-ray controls. It is a candidate like the others: the same held-out gate adopts or refuses it.
    // Following Blessing (1995) Acta Cryst. A51, 33-38, and SCALA/AIMLESS, Evans (2006) Acta Cryst. D62, 72-82
    const auto gon_opt = x.GetGoniometer();
    if (!gon_opt.has_value() || fulls.empty())
        return;
    const GoniometerAxis &gon = *gon_opt;
    const DiffractionGeometry geom = x.GetDiffractionGeometry();
    // 32 x 64 cells of equal solid angle (~5.6 deg) are fine against the ~30 deg an l = 6 feature spans.
    // The prior width of an l = 1 coefficient is the grid surfaces' per-cell 0.1.
    const SphericalHarmonicBasis basis = MakeSphericalHarmonicBasis(32, 64, 6, 0.1);
    std::vector<int32_t> cell(fulls.size(), -1);
    ParallelChunks(static_cast<int>(fulls.size()), ThreadsForWork(fulls.size(), nthreads), [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i) {
            const Obs &o = fulls[i];
            if (!std::isfinite(o.px) || !std::isfinite(o.py))
                continue;
            const Coord s1 = geom.LabCoord(o.px, o.py).Normalize();
            const Coord u = gon.GetTransformationAngle(gon.GetAngle_deg(o.image_number)) * s1;   // as RefineAbsorption
            cell[i] = SphericalHarmonicCell(basis, u.x, u.y, u.z);
        }
    });
    ApplyCellSurface(cell, basis.NCell(), n_iter, n_groups, "Absorption (crystal-frame spherical harmonics l<=6)",
                     /*resolution_gauge=*/false, &basis);
}

void RotationScaleMerge::RefineAbsorptionJoint(int n_iter, int n_groups) {
    // Pre-combined fulls of several sweeps: px/py hold the polar angles of the diffracted beam in the
    // crystal, on the joint merge's axes (BuildJointMergeInput) - one direction frame for every sweep, so a
    // chi or kappa series measures one surface from many directions.
    const SphericalHarmonicBasis basis = MakeSphericalHarmonicBasis(32, 64, 6, 0.1);
    std::vector<int32_t> cell(fulls.size(), -1);
    ParallelChunks(static_cast<int>(fulls.size()), ThreadsForWork(fulls.size(), nthreads), [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i) {
            const Obs &o = fulls[i];
            if (!std::isfinite(o.px) || !std::isfinite(o.py))
                continue;
            cell[i] = SphericalHarmonicCell(basis, std::sin(o.px) * std::cos(o.py), std::sin(o.px) * std::sin(o.py),
                                            std::cos(o.px));
        }
    });
    ApplyCellSurface(cell, basis.NCell(), n_iter, n_groups,
                     "Absorption across the sweeps (crystal-frame spherical harmonics l<=6)",
                     /*resolution_gauge=*/false, &basis);
}

void RotationScaleMerge::RefineAbsorptionTime(int n_iter, int n_groups) {
    // Time-dependent absorption: the same multiplicative surface as RefineAbsorption, but indexed by
    // (rotation, detector position) rather than by the de-rotated crystal-frame direction alone. For a rigid
    // absorber illuminating a fixed volume the two are the same model - the incident path depends on the
    // spindle angle only, which the per-frame scale already takes, and the exit path is then fixed in the
    // crystal frame. What breaks that factorisation is the diffracting volume moving through the sweep: a
    // crystal larger than the beam, a mis-centred loop, ice building up. The exit path then depends on the
    // spindle angle AND the direction, and no time-independent surface reaches it. XDS parameterises it the
    // same way, spending most of its correction budget there.
    // Following Kabsch (2010) Acta Cryst. D66, 133-144
    if (fulls.empty() || n_frames <= 0)
        return;
    // 12 time bins x a 10 x 10 detector grid = 1200 factors. Held out on unseen frames over 34 rotation
    // datasets and scored PER RESOLUTION SHELL - the gate's own whole-range ratio is lowered by any
    // resolution-dependent scale without a reflection getting tighter, so it cannot be trusted to choose a
    // grid. On that score the median gain only moves between 3.1 % and 4.1 % as the grid goes from 216 to
    // 2400 cells, so the grid is second order; 12 x 10 is where the net across the set is largest and where
    // fewest crystals are hurt, 3 of the 22 it engages on. The time axis wants to be coarse either way -
    // the crystal drifts through the beam slowly.
    // The time axis wants a fixed angular WIDTH, not a fixed bin count. Twelve bins is 7.5-30 deg
    // on an ordinary sweep, which is what it was tuned on; on a multi-turn sweep the same twelve are
    // 100+ deg each, and a surface meant to follow a crystal drifting through the beam can no longer
    // see the drift. Floored at twelve so this is bit-identical below 120 deg of sweep. Measured on a
    // four-turn sweep at 10 deg/bin: R_meas 0.098 -> 0.084, ISa 10.9 -> 13.5, and the existing
    // cross-validation still refuses the grid once the bins hold too little (2 deg/bin scores -3.6%).
    constexpr double TIME_BIN_DEG = 10.0;
    const auto gon_t = x.GetGoniometer();
    const double osc_t = gon_t ? std::fabs(gon_t->GetIncrement_deg()) : 0.0;
    const int NT = (osc_t > 1e-6)
                       ? std::max(12, static_cast<int>(std::lround(n_frames * osc_t / TIME_BIN_DEG)))
                       : 12;
    constexpr int ND = 10;   // detector bins per axis
    auto usable = [&](const Obs &o) {
        return o.group >= 0 && o.corr > 0.0f && std::isfinite(o.corr) && o.partiality >= min_partiality
               && std::isfinite(o.px) && std::isfinite(o.py);
    };
    // Equal-OCCUPANCY detector bins. An equal-width grid starves the edges and the corners, where a
    // half-empty cell is exactly where a free surface over-fits; equal occupancy also spends the grid
    // where the reflections are, which on a rotation dataset is the ring the lattice actually fills.
    const std::vector<int32_t> kept = KeptIndices(static_cast<int>(fulls.size()), nthreads,
                                                  [&](int i) { return usable(fulls[i]); });
    if (static_cast<int>(kept.size()) < NT * ND * ND)
        return;
    std::vector<float> vx(kept.size()), vy(kept.size());
    ParallelChunks(static_cast<int>(kept.size()), ThreadsForWork(kept.size(), nthreads), [&](int lo, int hi) {
        for (int j = lo; j < hi; ++j) { vx[j] = fulls[kept[j]].px; vy[j] = fulls[kept[j]].py; }
    });
    // Only the ND-1 bin edges are wanted, not the order of the millions of values between them: they
    // are order statistics, found on all threads without sorting.
    std::vector<size_t> rank(ND - 1);
    for (int i = 1; i < ND; ++i)
        rank[i - 1] = vx.size() * i / ND;
    const std::vector<float> ex = OrderStatistics(vx, rank, nthreads), ey = OrderStatistics(vy, rank, nthreads);
    const int frames_per_bin = std::max(1, n_frames / NT);
    std::vector<int32_t> cell(fulls.size(), -1);
    ParallelChunks(static_cast<int>(fulls.size()), ThreadsForWork(fulls.size(), nthreads), [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i) {
            const Obs &o = fulls[i];
            if (!usable(o)) continue;
            const int it = std::min(NT - 1, o.frame / frames_per_bin);
            const int ix = static_cast<int>(std::upper_bound(ex.begin(), ex.end(), o.px) - ex.begin());
            const int iy = static_cast<int>(std::upper_bound(ey.begin(), ey.end(), o.py) - ey.begin());
            cell[i] = (it * ND + ix) * ND + iy;
        }
    });
    ApplyCellSurface(cell, NT * ND * ND, n_iter, n_groups, "Absorption (time x detector 12x10x10)",
                     /*resolution_gauge=*/true);
}

void RotationScaleMerge::RefineModulation(int n_iter, int n_groups) {
    // Detector-plane modulation (flat-field): a smooth multiplicative factor over the position where a
    // reflection lands on the detector (predicted px, py). It absorbs detector-response and geometric
    // systematics that vary across the detector plane; symmetry-equivalents of one reflection land at
    // different positions as the crystal rotates, over-determining the surface. Because it is a property of
    // the detector + beam (not the rotation), the same correction concept transfers to stills.
    if (fulls.empty())
        return;
    // The grid spans the DETECTOR, not the reflections that happen to be present. Taking its extent from
    // the fulls made the cell size depend on how far INTEGRATION reached - reflections this surface never
    // fits, since it is fitted on the merged (in-resolution-range) ones alone. On a crystal integrated to
    // the detector corner but merged well short of it that is the difference between a grid the in-range
    // reflections over-determine and one they over-fit, and the cross-validation gate then flips between
    // engaging the surface and refusing it: 28.4% merged R_meas with it against 32.8% without, moving
    // non-monotonically as the integration limit was varied. Cells outside the data cost nothing - with no
    // observations in them their factor stays at 1.
    // On the detector plane: the box of the panels (the image itself where there is no panel table).
    const PlaneBox bounds = x.GetModules().PlaneBounds(x.GetXPixelsNumConv(), x.GetYPixelsNumConv());
    const float px0 = static_cast<float>(bounds.x0), py0 = static_cast<float>(bounds.y0);
    const float pxmax = static_cast<float>(bounds.x1 - bounds.x0);
    const float pymax = static_cast<float>(bounds.y1 - bounds.y0);
    if (!(pxmax > 0.0f) || !(pymax > 0.0f))
        return;
    // 24 rather than 16: held out on unseen frames, 16 -> 24 is worth 0.1-0.2 pp of merged R_meas,
    // while 24 -> 48 buys 0.02 and 64 is worse. The cross-validation gate below refuses the surface
    // outright where 24 is too fine for the data, so the finer grid needs no separate guard.
    constexpr int NB = 24;
    const float sx = NB / pxmax, sy = NB / pymax;
    std::vector<int32_t> cell(fulls.size(), -1);
    ParallelChunks(static_cast<int>(fulls.size()), ThreadsForWork(fulls.size(), nthreads), [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i) {
            const Obs &o = fulls[i];
            if (!std::isfinite(o.px) || !std::isfinite(o.py)) continue;
            const int ix = std::clamp(static_cast<int>((o.px - px0) * sx), 0, NB - 1);
            const int iy = std::clamp(static_cast<int>((o.py - py0) * sy), 0, NB - 1);
            cell[i] = ix * NB + iy;
        }
    });
    ApplyCellSurface(cell, NB * NB, n_iter, n_groups, "Modulation (detector-frame 24x24)",
                     /*resolution_gauge=*/true);
}

SurfaceGroupTerms SurfaceGroupOrder(const std::vector<RotationScaleMergeGPU::SurfaceTerm> &term,
                                    const std::vector<uint8_t> &term_parity, int n_groups, size_t nthreads) {
    // A stable counting sort by (group, parity), cut into chunks of terms: each chunk counts its own terms
    // of every group, then writes them into its own slots of the group's span. A group's terms come out in
    // term order however the terms are cut, so the cut only sets the speed; each chunk holds at least as
    // many terms as there are slots, so the counts stay small next to the terms they place.
    const size_t n = term.size(), nslot = 2 * static_cast<size_t>(n_groups);
    const int nch = static_cast<int>(ThreadsForWork(n, nthreads, std::max<size_t>(32768, nslot)));
    auto cpart = [n, nch](int c) { return n * static_cast<size_t>(c) / static_cast<size_t>(nch); };
    auto slot = [&](size_t k) { return 2 * static_cast<size_t>(term[k].group) + term_parity[k]; };
    std::vector<std::vector<int32_t>> pos(nch, std::vector<int32_t>(nslot, 0));
    ParallelChunks(nch, nthreads, [&](int clo, int chi) {
        for (int c = clo; c < chi; ++c)
            for (size_t k = cpart(c); k < cpart(c + 1); ++k) ++pos[c][slot(k)];
    });
    SurfaceGroupTerms g;
    for (int par = 0; par < 2; ++par) g.start[par].assign(n_groups + 1, 0);
    const size_t group_threads = ThreadsForWork(n_groups, nthreads);
    ParallelChunks(n_groups, group_threads, [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i)
            for (int par = 0; par < 2; ++par)
                for (int c = 0; c < nch; ++c) g.start[par][i + 1] += pos[c][2 * static_cast<size_t>(i) + par];
    });
    for (int par = 0; par < 2; ++par) {
        for (int i = 0; i < n_groups; ++i) g.start[par][i + 1] += g.start[par][i];
        g.term[par].resize(g.start[par][n_groups]);
    }
    // Each chunk's first slot in every group: after the group's start, the terms of the chunks before it.
    ParallelChunks(n_groups, group_threads, [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i)
            for (int par = 0; par < 2; ++par) {
                int32_t at = g.start[par][i];
                for (int c = 0; c < nch; ++c) {
                    const int32_t count = pos[c][2 * static_cast<size_t>(i) + par];
                    pos[c][2 * static_cast<size_t>(i) + par] = at;
                    at += count;
                }
            }
    });
    ParallelChunks(nch, nthreads, [&](int clo, int chi) {
        for (int c = clo; c < chi; ++c)
            for (size_t k = cpart(c); k < cpart(c + 1); ++k) {
                const auto &t = term[k];
                g.term[term_parity[k]][pos[c][slot(k)]++] = {t.I, t.sigma, t.corr, t.cell, static_cast<int32_t>(k)};
            }
    });
    return g;
}

void SurfaceReferenceSums(const SurfaceGroupTerms &gt, int parity, const std::vector<double> &A, int n_groups,
                          int nt, std::vector<double> &sw, std::vector<double> &swI, std::vector<double> &iref) {
    using RefTerm = SurfaceGroupTerms::RefTerm;
    ParallelChunks(n_groups, nt, [&](int glo, int ghi) {
        for (int g = glo; g < ghi; ++g) {
            double s_w = 0.0, s_wI = 0.0;
            auto add = [&](const RefTerm &t) {
                // Keep the intensity's own product together before it is weighted: w * ((I*corr)*a)
                // is what the loops this replaced summed, and w * I * corr * a rounds differently.
                // The score decides whether a surface is kept, so a last-place difference here can
                // flip a gain gate that is otherwise sitting on the fence.
                const double a = A[t.cell], Is = static_cast<double>(t.I) * t.corr * a;
                const double sc = static_cast<double>(t.sigma) * t.corr * a, w = 1.0 / (sc * sc);
                s_w += w; s_wI += w * Is;
            };
            if (parity >= 0) {
                for (int k = gt.start[parity][g]; k < gt.start[parity][g + 1]; ++k) add(gt.term[parity][k]);
            } else {
                // Both halves of the group together, in term order.
                int k0 = gt.start[0][g], k1 = gt.start[1][g];
                const int e0 = gt.start[0][g + 1], e1 = gt.start[1][g + 1];
                while (k0 < e0 || k1 < e1)
                    add(k1 == e1 || (k0 < e0 && gt.term[0][k0].at < gt.term[1][k1].at) ? gt.term[0][k0++] : gt.term[1][k1++]);
            }
            sw[g] = s_w; swI[g] = s_wI;
            iref[g] = s_w > 0.0 ? s_wI / s_w : std::numeric_limits<double>::quiet_NaN();
        }
    });
}

void SurfaceFitSums(const std::vector<RotationScaleMergeGPU::SurfaceTerm> &term, const std::vector<int32_t> &sel,
                    const std::vector<double> &iref, const std::vector<double> &A, int ncell, int nt,
                    std::vector<std::vector<double>> &tcross, std::vector<std::vector<double>> &tref2,
                    std::vector<double> &cross, std::vector<double> &ref2) {
    // The reference is a gather from an array as long as the group count, so it is asked for
    // SURFACE_PREFETCH terms ahead.
    constexpr int SURFACE_PREFETCH = 16;
    ParallelBlocks(static_cast<int>(sel.size()), nt, [&](int b, int lo, int hi) {
        std::vector<double> &xcross = tcross[b], &xref2 = tref2[b];
        std::fill(xcross.begin(), xcross.end(), 0.0);
        std::fill(xref2.begin(), xref2.end(), 0.0);
        for (int k = lo; k < hi; ++k) {
            if (k + SURFACE_PREFETCH < hi) Prefetch(&iref[term[sel[k + SURFACE_PREFETCH]].group]);
            const auto &o = term[sel[k]];
            const double Iref = iref[o.group], a = A[o.cell];   // NaN: the group has no weight
            const double Is = static_cast<double>(o.I) * o.corr * a, sc = static_cast<double>(o.sigma) * o.corr * a;
            if (!std::isfinite(Iref) || Iref <= 0.0 || !(sc > 0.0)) continue;
            const double w = 1.0 / (sc * sc);
            xcross[o.cell] += w * Is * Iref; xref2[o.cell] += w * Iref * Iref;
        }
    }, SURFACE_BLOCK);
    cross.assign(ncell, 0.0);
    ref2.assign(ncell, 0.0);
    for (size_t b = 0; b < tcross.size(); ++b)
        for (int c = 0; c < ncell; ++c) { cross[c] += tcross[b][c]; ref2[c] += tref2[b][c]; }
}

namespace {
    // Task t's share [n t / ntask, n (t + 1) / ntask) of n items. The exact sums do not depend on it.
    int TaskBegin(int n, int t, int ntask) { return static_cast<int>(static_cast<int64_t>(n) * t / ntask); }

    // One lane of a group's two sums (at most GROUP_LANE terms): both levels of each, exactly.
    inline void ExactGroupLane(const surface_exact::Record *rec, const double *uv, int lo, int hi,
                               double &s1w, double &s2w, double &s1p, double &s2p) {
        using namespace surface_exact;
        s1w = 0.0; s2w = 0.0; s1p = 0.0; s2p = 0.0;
        for (int k = lo; k < hi; ++k) {
            const Record &r = rec[k];
            double a, b;
            Split(r.wn * uv[2 * r.cell], GROUP_C1, GROUP_C2, a, b);
            s1w += a; s2w += b;
            Split(r.pn * uv[2 * r.cell + 1], GROUP_C1, GROUP_C2, a, b);
            s1p += a; s2p += b;
        }
    }

    // A group's sums of w and w I (its records' units), each its exact value rounded once.
    inline void ExactGroupSums(const surface_exact::Record *rec, const double *uv, int lo, int hi,
                               double &sw, double &sp) {
        using namespace surface_exact;
        double s1w, s2w, s1p, s2p;
        if (hi - lo <= GROUP_LANE) {
            ExactGroupLane(rec, uv, lo, hi, s1w, s2w, s1p, s2p);
            sw = s1w + s2w;
            sp = s1p + s2p;
            return;
        }
        Int128 vw{0, 0}, vp{0, 0};
        for (int k0 = lo; k0 < hi; k0 += GROUP_LANE) {
            ExactGroupLane(rec, uv, k0, std::min(hi, k0 + GROUP_LANE), s1w, s2w, s1p, s2p);
            Add(vw, FromPair(static_cast<int64_t>(s1w * GROUP_I1), static_cast<int64_t>(s2w * GROUP_I2), GROUP_SHIFT));
            Add(vp, FromPair(static_cast<int64_t>(s1p * GROUP_I1), static_cast<int64_t>(s2p * GROUP_I2), GROUP_SHIFT));
        }
        sw = ToDouble(vw, GROUP_K);
        sp = ToDouble(vp, GROUP_K);
    }
}

SurfaceExactTerms SurfaceExactOrder(const std::vector<RotationScaleMergeGPU::SurfaceTerm> &term,
                                    const std::vector<uint8_t> &term_parity, int n_groups, int ncell, int nt) {
    using namespace surface_exact;
    SurfaceExactTerms x;
    const int n_terms = static_cast<int>(term.size());
    x.start.assign(2 * static_cast<size_t>(n_groups) + 1, 0);
    for (int k = 0; k < n_terms; ++k) ++x.start[2 * term[k].group + term_parity[k] + 1];
    for (int b = 0; b < 2 * n_groups; ++b) x.start[b + 1] += x.start[b];
    std::vector<int32_t> order(n_terms);
    {
        std::vector<int32_t> fill(x.start.begin(), x.start.end() - 1);
        for (int k = 0; k < n_terms; ++k) order[fill[2 * term[k].group + term_parity[k]]++] = k;
    }
    x.rec.resize(n_terms);
    x.gw.resize(n_groups);
    x.gq.resize(n_groups);
    const int ntask = std::max(1, nt);
    std::vector<std::vector<int32_t>> tex(ntask, std::vector<int32_t>(ncell, NO_EXPONENT)), ter(tex);
    ParallelFor(ntask, nt, [&](int t) {
        for (int g = TaskBegin(n_groups, t, ntask); g < TaskBegin(n_groups, t + 1, ntask); ++g) {
            const int lo = x.start[2 * g], hi = x.start[2 * g + 2];
            GroupBound bound;
            for (int k = lo; k < hi; ++k) {
                const auto &o = term[order[k]];
                double w0, ic, q0;
                TermWeights(o.I, o.sigma, o.corr, w0, ic, q0);
                bound.Add(w0, ic, q0);
            }
            const int32_t ew = Exponent(bound.w), eq = Exponent(bound.q), ei = Exponent(bound.i);
            x.gw[g] = std::ldexp(1.0, ew);
            x.gq[g] = std::ldexp(1.0, eq);
            const double iw = std::ldexp(1.0, -ew), iq = std::ldexp(1.0, -eq);
            for (int k = lo; k < hi; ++k) {
                const auto &o = term[order[k]];
                double w0, ic, q0;
                TermWeights(o.I, o.sigma, o.corr, w0, ic, q0);
                x.rec[k] = {w0 * iw, q0 * iq, o.cell, 0};
                if (w0 > 0.0) {
                    tex[t][o.cell] = std::max(tex[t][o.cell], CrossExponent(eq, ei));
                    ter[t][o.cell] = std::max(ter[t][o.cell], Ref2Exponent(ew, ei));
                }
            }
        }
    });
    x.ex.assign(ncell, NO_EXPONENT);
    x.er.assign(ncell, NO_EXPONENT);
    for (int t = 0; t < ntask; ++t)
        for (int c = 0; c < ncell; ++c) {
            x.ex[c] = std::max(x.ex[c], tex[t][c]);
            x.er[c] = std::max(x.er[c], ter[t][c]);
        }
    x.sx.resize(ncell);
    x.sr.resize(ncell);
    for (int c = 0; c < ncell; ++c) {   // a cell without terms (NO_EXPONENT) is never read
        x.sx[c] = std::ldexp(1.0, -x.ex[c]);
        x.sr[c] = std::ldexp(1.0, -x.er[c]);
    }
    return x;
}

std::vector<double> SurfaceExactFactors(const std::vector<double> &A) {
    std::vector<double> uv(2 * A.size());
    for (size_t c = 0; c < A.size(); ++c) {
        const double v = 1.0 / A[c];
        uv[2 * c] = v * v * 0.0625;
        uv[2 * c + 1] = v * 0.25;
    }
    return uv;
}

void SurfaceExactRound(const SurfaceExactTerms &x, int parity, const std::vector<double> &uv, bool fit, int nt,
                       std::vector<double> &sw, std::vector<double> &swI, std::vector<int64_t> &cell_sums) {
    using namespace surface_exact;
    const int n_groups = static_cast<int>(x.gw.size()), ncell = static_cast<int>(x.ex.size());
    const int ntab = fit ? 4 * ncell : 0;
    const int b0 = parity == 1 ? 1 : 0, b1 = parity == 0 ? 1 : 2;   // a group's bins [2g + b0, 2g + b1)
    const int ntask = std::max(1, nt);
    std::vector<std::vector<int64_t>> part(ntask, std::vector<int64_t>(ntab, 0));
    ParallelFor(ntask, nt, [&](int t) {
        // The task's cell sums: both levels of cross and ref2 per cell, emptied into its integers
        // before any of them has met FIT_TERMS terms.
        std::vector<double> tab(ntab, 0.0);
        std::vector<int64_t> &out = part[t];
        int n_tab = 0;
        auto empty_tab = [&] {
            for (int i = 0; i < ntab; ++i) {
                out[i] += static_cast<int64_t>(tab[i] * (i & 1 ? FIT_I2 : FIT_I1));
                tab[i] = 0.0;
            }
            n_tab = 0;
        };
        for (int g = TaskBegin(n_groups, t, ntask); g < TaskBegin(n_groups, t + 1, ntask); ++g) {
            const int lo = x.start[2 * g + b0], hi = x.start[2 * g + b1];
            double s_w, s_p;
            ExactGroupSums(x.rec.data(), uv.data(), lo, hi, s_w, s_p);
            sw[g] = s_w * x.gw[g] * 16.0;
            swI[g] = s_p * x.gq[g] * 4.0;
            if (!fit || !(sw[g] > 0.0)) continue;
            const double iref = swI[g] / sw[g];
            if (!(iref > 0.0)) continue;
            // The group's terms of the fit, the cell's factor left out: w0 I corr Iref and w0 Iref^2,
            // each divided by its cell's power of two.
            const double rc = iref * x.gq[g], rr = iref * iref * x.gw[g];
            for (int k0 = lo; k0 < hi; k0 += FIT_TERMS) {
                const int k1 = std::min(hi, k0 + FIT_TERMS);
                if (n_tab + (k1 - k0) > FIT_TERMS) empty_tab();
                n_tab += k1 - k0;
                for (int k = k0; k < k1; ++k) {
                    const Record &r = x.rec[k];
                    double *e = &tab[4 * r.cell];
                    double c1, c2, r1, r2;
                    Split(r.pn * rc * x.sx[r.cell], FIT_C1, FIT_C2, c1, c2);
                    Split(r.wn * rr * x.sr[r.cell], FIT_C1, FIT_C2, r1, r2);
                    e[0] += c1; e[1] += c2; e[2] += r1; e[3] += r2;
                }
            }
        }
        empty_tab();
    });
    cell_sums.assign(ntab, 0);
    for (const auto &p : part)
        for (int i = 0; i < ntab; ++i) cell_sums[i] += p[i];
}

void SurfaceExactCellSums(const std::vector<int64_t> &cell_sums, const std::vector<int32_t> &ex,
                          const std::vector<int32_t> &er, const std::vector<double> &uv,
                          std::vector<double> &cross, std::vector<double> &ref2) {
    using namespace surface_exact;
    const int ncell = static_cast<int>(ex.size());
    cross.assign(ncell, 0.0);
    ref2.assign(ncell, 0.0);
    for (int c = 0; c < ncell; ++c) {
        if (ex[c] == NO_EXPONENT) continue;
        // the cell's factors 1 / A and 1 / A^2, out of uv exactly
        cross[c] = ToDouble(FromPair(cell_sums[4 * c], cell_sums[4 * c + 1], FIT_SHIFT), FIT_K - ex[c])
                   * (4.0 * uv[2 * c + 1]);
        ref2[c] = ToDouble(FromPair(cell_sums[4 * c + 2], cell_sums[4 * c + 3], FIT_SHIFT), FIT_K - er[c])
                  * (16.0 * uv[2 * c]);
    }
}

void RotationScaleMerge::ApplyCellSurface(const std::vector<int32_t> &cell, int ncell, int n_iter,
                                          int n_groups, const char *name, bool resolution_gauge,
                                          const SphericalHarmonicBasis *sh_basis) {
    ++run_counts.surface_calls;
    // Everything up to the first round - the terms, the shell weights, the group order or records - for the
    // TIMING line; the rounds are summed per Run (RunCounts).
    std::optional<TimingMark> setup_mark(std::in_place, *logger, "rsm/w surface set-up");
    // An observation on an ice ring is excluded from scaling, as the run's log says: its background is
    // the ring's, uneven round the azimuth, so it would teach a surface the ring rather than the
    // detector. So is one coarser than the scale fit's low-resolution limit (Unscaled). The `Is > 0` filter the fit once had hid this omission by dropping the over-subtracted
    // half of those observations.
    auto usable = [&](const Obs &o) {
        return o.group >= 0 && o.corr > 0.0f && std::isfinite(o.corr) && o.partiality >= min_partiality
               && !o.unscaled;
    };
    // The observations any of the passes below can use, in fulls order, with the four fields those
    // passes read copied out beside them. Around twenty passes follow, and each one used to reach back
    // into `fulls` for sixteen bytes of an eighty-byte Obs - so every pass paid four times the memory
    // traffic of the data it touched, over hundreds of megabytes. Copying once turns them into
    // sequential walks of a compact array. The copy keeps fulls order, so each sum below is formed
    // from exactly the same terms in exactly the same order.
    using Term = RotationScaleMergeGPU::SurfaceTerm;   // float I, sigma, corr, d; int32_t cell, group
    std::vector<Term> term;
    std::vector<uint8_t> term_parity;   // frame parity, read only by the group-ordered copy below
    // Which terms each pass walks, as positions in `term`. The cross-validated halves then cost half a
    // pass rather than a whole one with a skip; the full fit walks the array in order.
    std::vector<int32_t> idx_all, idx_even, idx_odd;
    // Every pass below runs on the device when the fulls are there: the terms, their group order and
    // the subsets' blocks are then built there too (RotationScaleMergeGPU::SurfaceBuildTerms), from the
    // resident fulls, this pass's cells and the current corr - the same arrays in the same orders.
    // Terms per block of the per-cell sums in the fit below: SURFACE_BLOCK (CorrectionSurfaceSums.h).
    // The rounds below add in exact sums (ExactSurfaceSums.h), the same bits on every path, thread count
    // and card, or in double sums of a fixed order (SurfaceGroupOrder .. SurfaceFitSums); chosen here.
    constexpr bool EXACT_SUMS = true;
    bool on_gpu = false;
    int n_terms = 0;
#ifdef JFJOCH_USE_CUDA
    on_gpu = gpu_active_ && fulls_on_device_;
    if (on_gpu) {
        surface_corr.resize(fulls.size());
        ParallelChunks(static_cast<int>(fulls.size()), ThreadsForWork(fulls.size(), nthreads), [&](int lo, int hi) {
            for (int i = lo; i < hi; ++i) surface_corr[i] = fulls[i].corr;
        });
        n_terms = gpu_->SurfaceBuildTerms(cell.data(), surface_corr.data(), min_partiality, ncell, n_groups,
                                          SURFACE_BLOCK, /*subsets=*/!EXACT_SUMS);
    }
#endif
    if (!on_gpu) {
        // Count what each chunk keeps, and how much of that sits on an even frame, so the second pass
        // can write straight into its own span of every list. Chunk boundaries depend on nothing but
        // the length and the worker count, so the lists come out in fulls order on every run.
        const size_t nf = fulls.size();
        const int nch = static_cast<int>(ThreadsForWork(nf, nthreads));
        auto cpart = [nf, nch](int t) { return nf * static_cast<size_t>(t) / static_cast<size_t>(nch); };
        std::vector<size_t> off(nch + 1, 0), eoff(nch + 1, 0);
        ParallelChunks(nch, nthreads, [&](int tlo, int thi) {
            for (int t = tlo; t < thi; ++t) {
                size_t keep = 0, even = 0;
                for (size_t i = cpart(t); i < cpart(t + 1); ++i) {
                    if (!usable(fulls[i]) || cell[i] < 0) continue;
                    ++keep;
                    if (!(fulls[i].frame & 1)) ++even;
                }
                off[t + 1] = keep; eoff[t + 1] = even;
            }
        });
        for (int t = 0; t < nch; ++t) { off[t + 1] += off[t]; eoff[t + 1] += eoff[t]; }
        term.resize(off[nch]);
        term_parity.resize(off[nch]);
        idx_all.resize(off[nch]);
        idx_even.resize(eoff[nch]);
        idx_odd.resize(off[nch] - eoff[nch]);
        ParallelChunks(nch, nthreads, [&](int tlo, int thi) {
            for (int t = tlo; t < thi; ++t) {
                size_t w = off[t], e = eoff[t], d = off[t] - eoff[t];
                for (size_t i = cpart(t); i < cpart(t + 1); ++i) {
                    const Obs &o = fulls[i];
                    if (!usable(o) || cell[i] < 0) continue;
                    const uint8_t parity = static_cast<uint8_t>(o.frame & 1);
                    term[w] = {o.I, o.sigma, o.corr, o.d, cell[i], o.group};
                    term_parity[w] = parity;
                    idx_all[w] = static_cast<int32_t>(w);
                    (parity ? idx_odd[d++] : idx_even[e++]) = static_cast<int32_t>(w);
                    ++w;
                }
            }
        });
        n_terms = static_cast<int>(term.size());
    }
    auto subset = [&](int parity) -> const std::vector<int32_t> & {
        return parity < 0 ? idx_all : (parity ? idx_odd : idx_even);
    };

    // Every pass below runs over one of these lists, ~22 times per surface, so the worker count is
    // set by how much data there is rather than by how many threads the machine has: a small dataset
    // on a large node would otherwise pay for 48 thread starts per pass to sum a few thousand terms.
    const int nt = static_cast<int>(ThreadsForWork(n_terms, nthreads));

    // --- The surface's RESOLUTION gauge ---------------------------------------------------------
    // Every symmetry equivalent of a reflection sits at one d, so a factor that is a function of d
    // alone multiplies a whole ASU group identically - and the group's reference is that group's own
    // weighted mean, i.e. a free parameter. Any such factor therefore cancels out of the fit exactly:
    // with A a function of d, w = 1/(sigma corr A)^2 and Is = I corr A both carry A, and `cross` and
    // `ref2` below come out numerically INDEPENDENT of it. The resolution direction of this surface is
    // a null direction of the objective, not a slowly-converging one - the round's update along it is
    // the same on every round, so the surface walks along it at constant speed until the [0.25, 4]
    // clamp stops it. That is what "NOT settled in n round(s)" reports, and why raising the cap from
    // 3 to 30 rounds took the walk ten times further rather than converging it.
    // Something has to push it, and what used to push it was a `Is > 0` filter on the observations
    // entering the fit: it dropped the negative half of a weak cell's measurements and left the
    // survivors up-fluctuated, so `cross` was inflated where the signal is weak - a bias that is a
    // function of the cell's signal-to-noise, hence of resolution. That filter is gone (see the fit
    // below), which takes the bulk of the push away at the source; the gauge stays because the null
    // direction is exact, so whatever else pushes along it - finite-sample noise in the update, the
    // clamp - would still walk it.
    // The null direction is removed at the parameterisation rather than being bounded by a round
    // count: after each round the surface is divided by its own weighted geometric mean WITHIN each
    // resolution shell, which projects out the component that is a function of d and leaves the
    // azimuthal / positional variation - what absorption and a flat field physically are. On the
    // same simulation that recovers a 12% cos(2 phi) flat field to CC 0.986 at full amplitude
    // while the radial ramp goes to 1.00. The projection removes the overall level too, so it
    // subsumes the global gauge below.
    // It is only a null direction where a cell sits at one resolution - a patch of the detector, which
    // is what the modulation and the time x detector cells are. A goniometer-frame cell collects
    // diffracted directions from the whole sweep, so its observations span most of the resolution
    // range; the shell means are then a mix over cells rather than a direction the data cannot see,
    // and projecting them out removes real absorption, which does vary with scattering angle. Measured
    // on four open sets (external per-shell CC against the deposited model, the surface applied alone):
    // +0.016 -> +0.022 and +0.017 -> +0.020 on the two where the surface is worth anything, no change on
    // the other two. That surface keeps the global level fix only (resolution_gauge false).
    // Equal-occupancy shells in s^2 = 1/d^2. The count is second order (8, 20 and 40 shells all leave
    // the residual ramp inside 1.5%); 20 is fine enough to follow a curved drift and coarse enough
    // that each shell still holds tens of thousands of observations.
    constexpr int NSHELL = 20;
    const int nshell = n_terms >= 100 * NSHELL ? NSHELL : 0;
    // Weight of cell c in shell s: the number of observations it holds there. Computed ONCE rather than
    // per round, so the projection is a fixed linear operator and the alternating fit below converges
    // against it. Not their statistical weight 1/sigma^2: sigma is smallest where little light arrives,
    // so a cell behind a shadow would carry the shell's mean, its large factor going onto the lit cells
    // as a small one. How much of a ring is shadowed varies with resolution, so that is a wave in the
    // merged intensities, one no shell-wise statistic can see. Measured on a sweep with a third of the
    // detector shadowed: 186x of ramp removed, 3x in <I> between shells against the deposited model.
    std::vector<double> shw(static_cast<size_t>(ncell) * nshell, 0.0);
    std::vector<double> shw_shell(nshell, 0.0), shw_cell(nshell > 0 ? ncell : 0, 0.0);
    std::vector<int32_t> group_shell(n_groups, 0);   // the shell each ASU group sits in, for the gate
#ifdef JFJOCH_USE_CUDA
    if (on_gpu && nshell > 0)
        gpu_->SurfaceShellWeights(n_terms, nshell, group_shell.data(), shw.data());
#endif
    if (!on_gpu && nshell > 0) {
        const int n_term = static_cast<int>(term.size());
        std::vector<float> s2(n_term);
        ParallelChunks(n_term, nt, [&](int lo, int hi) {
            for (int k = lo; k < hi; ++k)
                s2[k] = term[k].d > 0.0f ? 1.0f / (term[k].d * term[k].d) : 0.0f;
        });
        // The edges are order statistics of s2, so they are the same values however they are found.
        std::vector<size_t> rank(nshell - 1);
        for (int i = 1; i < nshell; ++i)
            rank[i - 1] = s2.size() * static_cast<size_t>(i) / static_cast<size_t>(nshell);
        const std::vector<float> edge = OrderStatistics(s2, rank, nt);
        std::vector<uint8_t> term_shell(n_term);
        ParallelChunks(n_term, nt, [&](int lo, int hi) {
            for (int k = lo; k < hi; ++k)
                term_shell[k] = static_cast<uint8_t>(std::upper_bound(edge.begin(), edge.end(), s2[k]) - edge.begin());
        });
        TimingMark shell_mark(*logger, "rsm/w shell weights");
        // A group's shell is the one of its last term in term order.
        for (size_t k = 0; k < term.size(); ++k)
            group_shell[term[k].group] = term_shell[k];
        // Counts, per chunk of terms and then added up: whole numbers, the same in any order.
        const int nch = static_cast<int>(ThreadsForWork(term.size(), nt, std::max<size_t>(32768, shw.size())));
        auto cpart = [&](int c) { return term.size() * static_cast<size_t>(c) / static_cast<size_t>(nch); };
        std::vector<std::vector<double>> part(nch, std::vector<double>(shw.size(), 0.0));
        ParallelChunks(nch, nt, [&](int clo, int chi) {
            for (int c = clo; c < chi; ++c)
                for (size_t k = cpart(c); k < cpart(c + 1); ++k) {
                    const Term &t = term[k];
                    const double sc = static_cast<double>(t.sigma) * t.corr;
                    if (!(sc > 0.0)) continue;
                    part[c][static_cast<size_t>(t.cell) * nshell + term_shell[k]] += 1.0;
                }
        });
        for (const auto &p : part)
            for (size_t i = 0; i < shw.size(); ++i) shw[i] += p[i];
    }
    for (int c = 0; c < ncell && nshell > 0; ++c)
        for (int s = 0; s < nshell; ++s) {
            const double v = shw[static_cast<size_t>(c) * nshell + s];
            shw_cell[c] += v;
            shw_shell[s] += v;
        }

    // The same terms once more, in ASU-group order (SurfaceGroupOrder). A separate copy rather than a
    // permutation: chasing every term through an index at random over a few hundred megabytes is the
    // locality this pass used to stay serial to keep. One copy per frame parity: most reference passes
    // are of one half (the cross-validation), and each then reads only its own. In exact sums
    // (EXACT_SUMS above) the records of SurfaceExactOrder take their place.
    SurfaceGroupTerms gterm;
    SurfaceExactTerms xterm;
    std::vector<int32_t> ex(ncell), er(ncell);   // the cells' fit exponents (SurfaceExactOrder)
    if (EXACT_SUMS) {
#ifdef JFJOCH_USE_CUDA
        if (on_gpu)
            gpu_->SurfaceExactSetup(ex.data(), er.data());
#endif
        if (!on_gpu) {
            xterm = SurfaceExactOrder(term, term_parity, n_groups, ncell, nt);
            ex = xterm.ex;
            er = xterm.er;
        }
    } else if (!on_gpu) {
        TimingMark order_mark(*logger, "rsm/w surface group order");
        gterm = SurfaceGroupOrder(term, term_parity, n_groups, nt);
    }
    setup_mark.reset();

    // The per-group reference of one subset with surface A applied - the first pass of both the fit
    // and the score.
    // iref is the reference itself, swI / sw, NaN where a group has no weight: the fit below reads one
    // array at random per term instead of two (CPU only).
    // In exact sums, the same walk gives the fit's cell sums against the reference too (`fit`): they are
    // left in cell_sums, for the surface factors uv.
    std::vector<double> sw(n_groups), swI(n_groups), iref(on_gpu || EXACT_SUMS ? 0 : n_groups);
    std::vector<double> uv;
    std::vector<int64_t> cell_sums;
    auto reference_round = [&](int parity, const std::vector<double> &A, bool fit) {
        if (EXACT_SUMS) {
            uv = SurfaceExactFactors(A);
#ifdef JFJOCH_USE_CUDA
            if (on_gpu) {
                cell_sums.resize(fit ? 4 * ncell : 0);
                gpu_->SurfaceExactRound(parity, uv.data(), fit, cell_sums.data());
                return;
            }
#endif
            SurfaceExactRound(xterm, parity, uv, fit, nt, sw, swI, cell_sums);
            return;
        }
#ifdef JFJOCH_USE_CUDA
        if (on_gpu) {
            gpu_->SurfaceReference(parity, A.data());
            return;
        }
#endif
        SurfaceReferenceSums(gterm, parity, A, n_groups, nt, sw, swI, iref);
    };
    auto reference = [&](int parity, const std::vector<double> &A, bool fit) {
        const auto start = std::chrono::steady_clock::now();
        reference_round(parity, A, fit);
        ++run_counts.surface_rounds;
        run_counts.round_seconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    };

    // Fit the per-cell factor over the subset {frame&1 == parity} (parity < 0 = all fulls), alternating
    // rounds against that subset's own reference (a prior pull to 1, then gauge-fixed within each
    // resolution shell where resolution_gauge, which also holds the overall scale) until the factors settle -
    // SURFACE_TOLERANCE on the rms |log| of the round's update - or n_iter rounds
    // have been spent. Returns the per-cell factor.
    int rounds_used = 0;
    bool settled = false;
    int n_clamped = 0;              // cells of the applied surface sitting on the [0.25, 4] bound
    double gauge_ramp = 1.0;        // outer/inner ratio of the resolution ramp the gauge removed
    auto fit_surface = [&](int parity) -> std::vector<double> {
        const std::vector<int32_t> &sel = subset(parity);
        std::vector<double> A(ncell, 1.0);
        // Per-block cell accumulators, allocated once for the whole fit rather than per round.
        const int nb = on_gpu || EXACT_SUMS ? 0 : ReductionBlocks(static_cast<int>(sel.size()), SURFACE_BLOCK);
        std::vector<std::vector<double>> tcross(nb, std::vector<double>(ncell)), tref2(nb, std::vector<double>(ncell));
        settled = false;
        n_clamped = 0;
        // What the resolution gauge takes out, accumulated over the rounds as a log per shell: the
        // walk along the null direction this fit would otherwise have made, which is worth reporting
        // because no other statistic of the run can see it.
        std::vector<double> removed(nshell, 0.0);
        std::vector<double> theta(sh_basis ? sh_basis->nterm : 0, 0.0);   // spherical-harmonic coefficients
        for (int it = 0; it < n_iter; ++it) {
            rounds_used = it + 1;
            reference(parity, A, true);
            // The cell's factor is the scale that carries the observation onto the reference, and it is
            // fitted by regressing the OBSERVATION on the reference: A = sum w Iref^2 / sum w Is Iref,
            // the inverse of the slope of Is against Iref. Not the other way round - a least-squares
            // slope is attenuated by the noise in its own regressor, by 1/(1 + (sigma/I)^2), and an
            // observation carries all of a reflection's noise where the reference carries about 1/n of
            // it. That attenuation is a property of the cell's signal-to-noise, hence of where the cell
            // sits on the detector, so with Is as the regressor the bias is a smooth radial ramp - which
            // the gauge fix spreads over the whole surface and the n_iter rounds compound, and which no
            // even/odd cross-validation can see because both halves carry it equally. The per-frame
            // scale (FitScalingFrames) already regresses this way round.
            // A NEGATIVE observation is a legitimate measurement of a weak reflection and enters both
            // sums as it stands. Both are linear in Is - there is no logarithm and no division by it
            // here, unlike the relative-B fits above, which regress log(Iref/Is) and do need Is > 0 -
            // so the only thing a sign filter would protect is the division by `cross` below, and that
            // is cheaper to guard directly. Selecting on the sign instead keeps the up-fluctuated half
            // of a weak cell and inflates `cross` by the truncated mean, which is a bias in the cell's
            // own signal-to-noise: simulated on a flat truth, it suppressed a shell at I/sigma = 1 by
            // 40% over 30 rounds and left a 16x16 flat field at outer I/sigma = 0.5 with 1.9x its true
            // amplitude and CC 0.48 to the truth, where keeping the negatives gives 1.04x and 0.97.
            // Blocked over the subset, each block summing into its own cells: unlike the pass above
            // there is no ordering that keeps threads off each other's bins, and there are only ncell
            // of them, so per-block copies are cheap and the fixed blocks keep it the same at any -N.
            std::vector<double> cross(ncell, 0.0), ref2(ncell, 0.0);
            if (EXACT_SUMS) {
                SurfaceExactCellSums(cell_sums, ex, er, uv, cross, ref2);
            } else {
#ifdef JFJOCH_USE_CUDA
                if (on_gpu)
                    gpu_->SurfaceFitSums(parity < 0 ? 2 : parity, cross.data(), ref2.data());
#endif
                if (!on_gpu)
                    SurfaceFitSums(term, sel, iref, A, ncell, nt, tcross, tref2, cross, ref2);
            }
            std::vector<double> dsorted = cross;
            std::nth_element(dsorted.begin(), dsorted.begin() + dsorted.size() / 2, dsorted.end());
            const double lambda = 0.1 * std::max(1e-30, dsorted[dsorted.size() / 2]);
            // One damped Gauss-Newton step on log A per round, with a N(0, SURFACE_PRIOR_SIGMA^2) prior on
            // each cell's log factor. ref2 is the Fisher information of the cell's log scale (the inverse
            // variance of the slope of Is against Iref) and ref2 - cross is its first-order residual, of
            // either sign - so a cell whose negatives outweigh its positives needs no special case.
            // The prior is what regularises. `lambda` used to be called a Tikhonov pull, but in the old
            // update (ref2 + lambda) / (cross + lambda) it cancels at the fixed point, ref2 = cross: it only
            // slowed a weak cell to cross / (cross + lambda) of its step, so the 30-round cap did the
            // regularising as early stopping, and a weak cell was still walking when the cap hit it -
            // most of what "NOT settled" reported. Here lambda is kept for that damping alone (the
            // undamped step oscillates on some surfaces), and the prior sets the fixed point:
            // ref2 - cross = P log A, so a cell's factor moves off 1 in proportion to the information it
            // carries against the fixed prior precision P - a cell whose observations say little stays
            // near 1 instead of being fitted to its noise and pinned on the clamp.
            // SURFACE_PRIOR_SIGMA = 0.1 against 0.2 on six open sets, external per-shell CC against the
            // deposited model: 0.1 is as good or better on 13 of 18 surfaces, and settles in fewer rounds.
            constexpr double SURFACE_PRIOR_SIGMA = 0.1;
            const double P = 1.0 / (SURFACE_PRIOR_SIGMA * SURFACE_PRIOR_SIGMA);
            std::vector<double> lnext(ncell);
            if (sh_basis) {
                // The cells are fine direction bins and log A is held to the span of the spherical
                // harmonics: the same per-cell sums and damping, one step on the coefficients, whose
                // own prior replaces the per-cell one.
                lnext = SphericalHarmonicStep(*sh_basis, ref2, cross, lambda, theta);
            } else {
                for (int c = 0; c < ncell; ++c) {
                    lnext[c] = std::log(A[c]);
                    if (ref2[c] > 0.0)
                        lnext[c] += (ref2[c] - cross[c] - P * lnext[c]) / (ref2[c] + P + lambda);
                }
            }
            if (!(resolution_gauge && nshell > 0)) {
                // The overall level is a null direction of every surface: fix it at 1.
                double acc = 0.0, wsum = 0.0;
                for (int c = 0; c < ncell; ++c) if (ref2[c] > 0.0) { acc += ref2[c] * lnext[c]; wsum += ref2[c]; }
                if (wsum > 0.0)
                    for (int c = 0; c < ncell; ++c) lnext[c] -= acc / wsum;
            } else {
                // Project out the component that is a function of resolution: the weighted mean of
                // log A within each shell, carried back to a cell in the proportion in which that
                // cell's observations sit in each shell.
                std::vector<double> ms(nshell, 0.0);
                for (int s = 0; s < nshell; ++s) {
                    if (!(shw_shell[s] > 0.0)) continue;
                    double acc = 0.0;
                    for (int c = 0; c < ncell; ++c) acc += shw[static_cast<size_t>(c) * nshell + s] * lnext[c];
                    ms[s] = acc / shw_shell[s];
                    removed[s] += ms[s];
                }
                for (int c = 0; c < ncell; ++c) {
                    if (!(shw_cell[c] > 0.0)) continue;
                    double acc = 0.0;
                    for (int s = 0; s < nshell; ++s) acc += shw[static_cast<size_t>(c) * nshell + s] * ms[s];
                    lnext[c] -= acc / shw_cell[c];
                }
            }
            double step2 = 0.0;
            int n_step = 0;
            n_clamped = 0;
            for (int c = 0; c < ncell; ++c) {
                const double next = std::clamp(std::exp(lnext[c]), 0.25, 4.0);
                if (ref2[c] > 0.0) {
                    step2 += std::pow(std::log(next / A[c]), 2);
                    ++n_step;
                    if (next <= 0.2500001 || next >= 3.9999999) ++n_clamped;
                }
                A[c] = next;
            }
            if (n_step > 0 && std::sqrt(step2 / n_step) < SURFACE_TOLERANCE) {
                settled = true;
                break;
            }
        }
        if (resolution_gauge && nshell > 0)
            gauge_ramp = std::exp(*std::max_element(removed.begin(), removed.end())
                                  - *std::min_element(removed.begin(), removed.end()));
        return A;
    };
    // Cross-validate on the half-set agreement it is meant to improve. Fit the surface on the even
    // frames and merge the ODD frames with it; fit it on the odd frames and merge the EVEN frames with
    // it; then correlate the two half-set means within each resolution shell, and compare with the same
    // two halves merged with no surface. Each half is corrected by a surface it did not help to fit, so
    // a surface fitted to noise adds independent noise to both and lowers the correlation, and only a
    // correction the two halves share raises it: no margin is needed, the null already sits below zero.
    // Within a shell a correlation is blind to a scale that is a function of resolution, which is the
    // one component this surface cannot determine.
    // It replaces a held-out sum|Is - Iref| / sum Iref over the whole range, which two things made
    // disagree with the external referent. Pooled over every shell the fit reaches, it was carried by
    // shells past the resolution the merge keeps: on one set 8 of 20 shells held <I/sigma> < 0.1 and a
    // quarter of the numerator, where any spread in A raises |Is - Iref| (Is is A times noise) whether
    // the surface is right or not. And it counted each residual at full weight where the merge weights it
    // by 1/(sigma corr A)^2. Measured on twelve open sets, each surface alone against per-shell CC to the
    // deposited model: of the surfaces that move that CC by more than 0.005 either way, the old gate
    // took the model's side on 6 of 12 and this one on 13 of 14. The old gate's 2% margin was not what
    // stood between the two: below it sat surfaces worth +0.017 and +0.009 and surfaces worth -0.026
    // and -0.013 alike, so no threshold on that score separates them.
    const int nsh_cc = nshell > 0 ? nshell : 1;
    auto half_means = [&](int parity, const std::vector<double> &A) {
        reference(parity, A, false);
#ifdef JFJOCH_USE_CUDA
        if (on_gpu)
            gpu_->SurfaceGetReference(sw.data(), swI.data());
#endif
        std::vector<double> m(n_groups, std::numeric_limits<double>::quiet_NaN());
        for (int g = 0; g < n_groups; ++g)
            if (sw[g] > 0.0) m[g] = swI[g] / sw[g];
        return m;
    };
    // The correlation within every bin of shells, in one walk over the groups, summed separately for
    // each of GATE_BLOCKS blocks of groups so the gain below can also be read with one block left out.
    struct Sums { double n = 0, sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0; };
    auto add = [](Sums &a, const Sums &b) {
        a.n += b.n; a.sx += b.sx; a.sy += b.sy; a.sxx += b.sxx; a.syy += b.syy; a.sxy += b.sxy;
    };
    auto corr = [](const Sums &u) {
        const double vx = u.sxx - u.sx * u.sx / u.n, vy = u.syy - u.sy * u.sy / u.n;
        return vx > 0.0 && vy > 0.0 ? (u.sxy - u.sx * u.sy / u.n) / std::sqrt(vx * vy)
                                    : std::numeric_limits<double>::quiet_NaN();
    };
    constexpr int GATE_BLOCKS = 20;
    auto block_sums = [&](const std::vector<double> &x, const std::vector<double> &y) {
        std::vector<Sums> sum(static_cast<size_t>(GATE_BLOCKS) * nsh_cc);
        for (int g = 0; g < n_groups; ++g) {
            if (!std::isfinite(x[g]) || !std::isfinite(y[g])) continue;
            Sums &u = sum[static_cast<size_t>(g % GATE_BLOCKS) * nsh_cc + group_shell[g]];
            u.n += 1; u.sx += x[g]; u.sy += y[g]; u.sxx += x[g] * x[g]; u.syy += y[g] * y[g]; u.sxy += x[g] * y[g];
        }
        return sum;
    };
    auto shell_sums = [&](const std::vector<Sums> &sum, int skip) {   // over every block but `skip`
        std::vector<Sums> t(nsh_cc);
        for (int b = 0; b < GATE_BLOCKS; ++b)
            if (b != skip)
                for (int sh = 0; sh < nsh_cc; ++sh) add(t[sh], sum[static_cast<size_t>(b) * nsh_cc + sh]);
        return t;
    };
    const std::vector<double> ident(ncell, 1.0);
    const std::vector<double> A_even = fit_surface(0), A_odd = fit_surface(1);
    const std::vector<Sums> sum0 = block_sums(half_means(1, ident), half_means(0, ident));
    const std::vector<Sums> sum1 = block_sums(half_means(1, A_even), half_means(0, A_odd));
    // A correlation is read on 50 groups or more. On a small cell - a few hundred unique
    // reflections - no shell holds that many, and every surface was refused without having been
    // looked at. Adjacent shells are pooled until a bin holds 50, which leaves the shells as they
    // are wherever each already does; a short remainder at the high-resolution end joins the bin
    // before it. The bins are drawn once, on all the groups.
    std::vector<int> bin_of(nsh_cc, -1);
    {
        const std::vector<Sums> t = shell_sums(sum0, -1);
        double n_bin = 0.0;
        int n_bins = 0, first = 0;
        for (int sh = 0; sh < nsh_cc; ++sh) {
            n_bin += t[sh].n;
            if (n_bin >= 50) {
                for (int k = first; k <= sh; ++k) bin_of[k] = n_bins;
                ++n_bins;
                first = sh + 1;
                n_bin = 0.0;
            }
        }
        for (int k = first; k < nsh_cc && n_bins > 0; ++k) bin_of[k] = n_bins - 1;
    }
    // Each bin's change is taken on Fisher's z = atanh(CC), not on CC itself. CC1/2 is S / (S + E),
    // and on the shells a multiplicative error matters in - the strong ones - it sits at 0.99-0.9996,
    // where removing a third of E moves it by 0.0003: averaged as it stands, every shell counting alike,
    // the shells of pure noise past the reach of the data (each +-0.01) set the sign. That refused the
    // detector surface on EIGER2 16M sets where it improved 16 of 20 shells - mean change in CC -0.0003
    // to -0.0008 - and adopting it raised ISa 33 -> 40 and 10 -> 14 and lowered the lowest-shell R_meas
    // 0.030 -> 0.028 and 0.059 -> 0.048. On z a change of E by a given fraction is worth the same at any
    // CC, and a shell of noise still only adds its own +-0.01.
    // Following Fisher (1915) Biometrika 10, 507-521
    auto mean_dz = [&](int skip) {
        const std::vector<Sums> t0 = shell_sums(sum0, skip), t1 = shell_sums(sum1, skip);
        std::vector<Sums> b0(nsh_cc), b1(nsh_cc);
        for (int sh = 0; sh < nsh_cc; ++sh)
            if (bin_of[sh] >= 0) { add(b0[bin_of[sh]], t0[sh]); add(b1[bin_of[sh]], t1[sh]); }
        double dz = 0.0;
        int n = 0;
        for (int k = 0; k < nsh_cc; ++k) {
            const double c0 = corr(b0[k]), c1 = corr(b1[k]);
            if (std::isfinite(c0) && std::isfinite(c1)) { dz += std::atanh(c1) - std::atanh(c0); ++n; }
        }
        return n > 0 ? dz / n : 0.0;
    };
    // The gain is a measurement, and its standard error is the delete-a-block jackknife over the unique
    // reflections: the sampling error of the statistic itself, not its spread over the shells (a
    // correction that matters at low resolution only varies from shell to shell for real, and a small
    // cell has one bin and no spread at all).
    const double gain = mean_dz(-1);
    std::vector<double> gain_without(GATE_BLOCKS);
    for (int b = 0; b < GATE_BLOCKS; ++b) gain_without[b] = mean_dz(b);
    const double gain_se = DeleteBlockJackknifeSE(gain_without);
    if (!(gain > 0.0)) {
        logger->Info("{} correction: not cross-validated (held-out half-set CC {:+.4f} +- {:.4f} per shell on "
                    "Fisher's z, skipped)", name, gain, gain_se);
        return;
    }
    const std::vector<double> A = fit_surface(-1);
    // A fit still moving when the round cap stops it applies wherever the cap caught it, so its gain
    // has to be more than noise: two standard errors. A settled fit is judged on its gain alone, as the
    // expected change of the held-out agreement - a surface whose gain is real but within its error
    // (each of several on one photon-counting sweep, which together took ISa 18 -> 27) is still worth
    // more kept than refused. What the rule removes is a fit that walked: on a split crystal the
    // crystal-frame surfaces' steps grew round after round onto the clamp (875 of 2048 cells) at gains of
    // +0.06 +- 0.11 and +0.03 +- 0.05, and took R_meas from 0.70 to 0.97.
    if (!settled && !(gain > 2.0 * gain_se)) {
        logger->Info("{} correction: not settled in {} round(s) and held-out half-set CC {:+.4f} +- {:.4f} per "
                    "shell on Fisher's z within two errors, skipped ({} of {} cells on the [0.25, 4] clamp)",
                    name, rounds_used, gain, gain_se, n_clamped, ncell);
        return;
    }
    ParallelChunks(static_cast<int>(fulls.size()), ThreadsForWork(fulls.size(), nthreads), [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i)
            if (cell[i] >= 0)
                fulls[i].corr = static_cast<float>(fulls[i].corr * A[cell[i]]);
    });
    logger->Info("{} correction: cross-validated, held-out half-set CC {:+.4f} +- {:.4f} per shell on Fisher's z; {} in {} round(s); "
                "resolution gauge removed a {:.2f}x ramp; {} of {} cells on the [0.25, 4] clamp",
                name, gain, gain_se, settled ? "settled" : "NOT settled",
                rounds_used, gauge_ramp, n_clamped, ncell);
}

void RotationScaleMerge::ComputeSmoothGWindow(const std::vector<double> &g, int window, double g_floor,
                                              std::vector<double> &g_smooth) const {
    const int n = static_cast<int>(g.size());
    const int half = window / 2;
    g_smooth.assign(n, NAN);

    // The caller is the scaling loop, which runs BEFORE DropCollapsedScales, so a frame the crystal
    // did not diffract on is still here. The window average is a GEOMETRIC mean, so left in it such a
    // frame would drag its whole window down by its logarithm AND be lifted toward its neighbours -
    // which is how it would escape the guard that is meant to drop it. A frame already below the
    // guard's floor is therefore left out of every window and keeps its own fitted scale (g_smooth
    // stays NAN, which the caller reads as "leave this frame alone"), so what reaches
    // DropCollapsedScales is the scale the fit actually produced.
    //
    // The floor is the guard's, read the same way: MIN_CREDIBLE_SCALE_RATIO of the run's typical frame,
    // passed in by the loop.
    // Each frame's logarithm once, not once per window it falls in.
    std::vector<double> log_g(n, 0.0);
    std::vector<uint8_t> credible(n, 0);
    for (int f = 0; f < n; ++f)
        if (frame_scaled_scratch[f] && std::isfinite(g[f]) && g[f] >= g_floor) {
            credible[f] = 1;
            log_g[f] = std::log(g[f]);
        }
    for (int o = 0; o < n; ++o) {
        if (!credible[o]) continue;
        double sum_log = 0.0;
        int count = 0;
        for (int j = std::max(0, o - half); j <= std::min(n - 1, o + half); ++j) {
            if (credible[j]) {
                sum_log += log_g[j];
                ++count;
            }
        }
        if (count > 0) g_smooth[o] = std::exp(sum_log / count);
    }
}

// Drop the observations of any frame whose scale fitted far below the run's typical frame, reporting the
// per-frame factor the caller has to apply to its corr (1 where nothing changed, 0 where the frame is
// dropped). Returns false when there was nothing to drop.
//
// A collapsed G multiplies the frame's intensities by 1/G AND its sigmas by the same factor, so no
// downstream test can recognise it: the merge's n-sigma outlier cut scales with the very number that is
// wrong. Only a total collapse gives itself away, by overflowing corr to infinity.
//
// The frame is dropped rather than handed a substitute scale because the collapse is not a fitting
// artefact to be regularised away - these frames carry hundreds of reflections, so the fit is perfectly
// well determined, and what it determines is that the frame holds no diffraction. Giving it the run
// median (or, measured, the geometric mean of its neighbours) merges that frame's noise at the full
// weight of a good frame, which is worse than leaving it out: on a rotation crystal whose lattice stops
// explaining the last fifth of the sweep, substituting cost 4x in R_meas and 5x in ISa against dropping.
bool RotationScaleMerge::DropCollapsedScales(const std::vector<uint8_t> &fitted_mask,
                                             std::vector<double> &g,
                                             std::vector<uint8_t> &apply,
                                             std::vector<double> &ratio) const {
    const int n = static_cast<int>(g.size());
    apply.assign(n, 0);
    ratio.assign(n, 1.0);

    // Against the run's typical frame (TypicalFrameScale), the frame the scaling loop pins its gauge to,
    // not against the median frame. On a sweep that spent most of its turn out of the beam the median is
    // itself a dead frame, and it walks: the dead frames' scales slide toward zero round after round
    // (an empty frame's scale has no fixed point above zero), the median and the floor slide with them,
    // and the frames on the floor cross it, re-enter the smoothing window at their neighbours' scale and
    // cross it again - so the loop never settled, and which frames were merged depended on the round it
    // stopped on. Measured on a lysozyme sweep two thirds out of the beam, where the median frame sat at
    // a sixth of the typical one: the floor fell 2.4x in one loop, and the same loop ended by two
    // stopping rules merged R_meas 287% and 685%; with the floor on the typical frame it merges 81%,
    // CC1/2 0.93 -> 0.97, model R-free 0.330 -> 0.327. Where most of the sweep diffracts the
    // median and the typical frame are the same frame and nothing changes. The fulls keep the median
    // (DropCollapsedFullScales): their scales are not gauge-pinned, and amplified fulls of a frame that
    // was not quite dropped pull a cubic mean up onto themselves.
    std::vector<double> fitted;
    fitted.reserve(n);
    for (int f = 0; f < n; ++f)
        if (fitted_mask[f] && std::isfinite(g[f]) && g[f] > 0.0)
            fitted.push_back(g[f]);
    if (fitted.empty())
        return false;

    const size_t mid = fitted.size() / 2;
    std::nth_element(fitted.begin(), fitted.begin() + mid, fitted.end());
    const double g_median = fitted[mid];
    std::vector<int64_t> n_obs(n, 0);
    for (int f = 0; f < n; ++f)
        if (fitted_mask[f] && std::isfinite(g[f]) && g[f] > 0.0) n_obs[f] = frame_count[f];
    const double g_typ = TypicalFrameScale(g, n_obs);
    const double g_floor = g_typ * MIN_CREDIBLE_SCALE_RATIO;

    int n_dropped = 0;
    double worst = 1.0;
    for (int f = 0; f < n; ++f) {
        if (!fitted_mask[f] || !std::isfinite(g[f]) || g[f] <= 0.0 || g[f] >= g_floor)
            continue;
        apply[f] = 1;
        ratio[f] = 0.0;             // zero corr = out of the combine, the merge and the error model
        worst = std::max(worst, g_typ / g[f]);
        g[f] = g_median;            // keep the median in g so this frame cannot drag a smoothing window
        ++n_dropped;
    }
    if (n_dropped > 0)
        logger->Warning("Dropped {} frame(s) whose scale came out more than {:.0f}x below the run's typical "
                       "frame (worst {:.0f}x) - a scale that small says the frame holds no diffraction, and "
                       "using it would amplify the frame's intensities, and its sigmas with them, "
                       "by the same factor",
                       n_dropped, 1.0 / MIN_CREDIBLE_SCALE_RATIO, worst);
    return n_dropped > 0;
}

// The same guard on the scale-fulls pass, which refits G from scratch and so can collapse a frame the
// partials guard passed. Detection and remedy are both DropCollapsedScales': the frame's fulls leave the
// merge. Merging them unscaled - the old behaviour - asserts G = 1 for a frame whose scale is
// demonstrably not 1, which is worse than leaving it out altogether.
bool RotationScaleMerge::DropCollapsedFullScales(bool from_staging) {
    // The Unity model leaves corr = 1/G, and every full of a frame carries that frame's G. A full whose
    // frame was NOT fitted still carries the 1.0 the combine gave it, on both the host and the device
    // path - those are not measurements of anything and must stay out of the median, or a run with many
    // unfitted frames drags the median toward 1 and the floor with it.
    // Frame and corr are the only two fields of the eighty this needs, and after a device scale-fulls
    // they are still sitting in the staging arrays the download filled, in the same order - so read the
    // eight bytes from there rather than striding the whole fulls array. The host scale-fulls path fits
    // corr onto the fulls themselves and has no staging to read.
    std::vector<double> g_frame(n_frames, NAN);
    if (from_staging)
        for (size_t i = 0; i < fulls.size(); ++i) {
            const int f = fulls_staging.frame[i];
            const float c = fulls_staging.corr[i];
            if (f >= 0 && f < n_frames && std::isfinite(c) && c > 0.0f && c != 1.0f)
                g_frame[f] = 1.0 / static_cast<double>(c);
        }
    else
        for (const auto &o : fulls)
            if (o.frame >= 0 && o.frame < n_frames && std::isfinite(o.corr) && o.corr > 0.0f
                && o.corr != 1.0f)
                g_frame[o.frame] = 1.0 / static_cast<double>(o.corr);

    // The median, not the precision-weighted typical frame - see DropCollapsedScales.
    std::vector<double> fitted;
    fitted.reserve(g_frame.size());
    for (const double gf : g_frame)
        if (std::isfinite(gf) && gf > 0.0)
            fitted.push_back(gf);
    if (fitted.empty())
        return false;
    const size_t mid = fitted.size() / 2;
    std::nth_element(fitted.begin(), fitted.begin() + mid, fitted.end());
    const double fitted_median = fitted[mid];
    const double g_floor = fitted_median * MIN_CREDIBLE_SCALE_RATIO;

    int n_dropped = 0, n_frames_dropped = 0;
    double worst = 1.0;
    for (int f = 0; f < n_frames; ++f)
        if (std::isfinite(g_frame[f]) && g_frame[f] < g_floor) {
            worst = std::max(worst, fitted_median / g_frame[f]);
            frame_in_merge[f] = 0;   // out of the merge, so out of the disposition ledger's denominator
            ++n_frames_dropped;
        }
    // With no frame below the floor there is nothing for the walk below to zero, and it is a pass over
    // every full - which is the usual case, once per Run.
    if (n_frames_dropped > 0)
        for (auto &o : fulls) {
            if (o.frame < 0 || o.frame >= n_frames)
                continue;
            const double gf = g_frame[o.frame];
            if (!std::isfinite(gf) || gf >= g_floor)
                continue;
            o.corr = 0.0f;          // zero corr = out of the merge and the error model
            ++n_dropped;
        }
    if (n_dropped > 0)
        logger->Warning("Dropped {} frame(s) / {} full(s) whose scale came out more than {:.0f}x below "
                       "the run median (worst {:.0f}x) - a scale that small says the frame holds no "
                       "diffraction",
                       n_frames_dropped, n_dropped, 1.0 / MIN_CREDIBLE_SCALE_RATIO, worst);
    return n_dropped > 0;
}

bool RotationScaleMerge::UsableFull(const Obs &o) const {
    if (o.group < 0) return false;
    if (!frame_cell_ok[o.frame]) return false;
    if (!(o.corr > 0.0f) || !std::isfinite(o.corr)) return false;
    if (o.partiality < min_partiality) return false;
    const float I_corr = o.I * o.corr, sigma_corr = o.sigma * o.corr;
    return std::isfinite(I_corr) && std::isfinite(sigma_corr) && sigma_corr > 0.0f;
}

void RotationScaleMerge::Combine() {
    // `fulls` is not cleared: LayOutFulls writes every record, so its old contents only save the
    // resize there from constructing them again.
    g_full.assign(n_frames, 1.0);
    fulls_dropped_overloaded = 0;
    const int n_run = static_cast<int>(rawrun_start.size());

    // A raw hkl's partials lie a frame apart in memory, and the work on one rocking event is long
    // enough that the CPU does not reach the next runs' loads on its own - the combine waited on a
    // cache miss for nearly every partial. So each run asks for the partials of the run
    // COMBINE_PREFETCH_RUNS ahead, and for the reflections of the run half as far ahead, whose partials
    // - which say where the reflections are - were asked for that many runs before.
    constexpr int COMBINE_PREFETCH_RUNS = 8;
    auto prefetch_run = [&](int r) {
        if (r < n_run)
            for (int p = rawrun_start[r]; p < rawrun_start[r] + rawrun_count[r]; ++p) {
                const char *o = reinterpret_cast<const char *>(&partials[perm[p]]);
                Prefetch(o);
                Prefetch(o + sizeof(PartialObs) - 1);
            }
        const int rr = r - COMBINE_PREFETCH_RUNS / 2;
        if (rr < n_run)
            for (int p = rawrun_start[rr]; p < rawrun_start[rr] + rawrun_count[rr]; ++p) {
                const char *o = reinterpret_cast<const char *>(partials[perm[p]].r);
                Prefetch(o);
                Prefetch(o + sizeof(Reflection) - 1);
            }
    };

    // Combine one raw-hkl run into fulls, appended to `out`. Independent per run (the events of one hkl
    // touch no shared state), so runs parallelise cleanly. Returns the number of usable partials seen.
    // `dump` (serial path only) writes each emitted full for the diagnostic observation dump.
    auto process_rawrun = [&](int r, std::vector<Obs> &out, std::ostream *dump, int64_t &n_overloaded) -> size_t {
        prefetch_run(r + COMBINE_PREFETCH_RUNS);
        const int lo = rawrun_start[r], hi = rawrun_start[r] + rawrun_count[r];
        std::vector<int32_t> ev;   // usable perm-indices of this raw hkl, in image-number order
        ev.reserve(hi - lo);
        for (int p = lo; p < hi; ++p) {
            const PartialObs &o = partials[perm[p]];
            if (!std::isfinite(o.corr) || o.corr <= 0.0f) continue;
            if (!std::isfinite(o.r->I) || !std::isfinite(o.r->sigma) || o.r->sigma <= 0.0f) continue;
            ev.push_back(perm[p]);
        }
        const int group = rawrun_group[r];

        size_t i = 0;
        while (i < ev.size()) {
            size_t kk = i + 1;
            // A pre-combined full is a whole event already (SweepSegment).
            if (segments.empty()) {
                float last_frame = partials[ev[i]].r->image_number;
                while (kk < ev.size()) {
                    const float frame = partials[ev[kk]].r->image_number;
                    if (frame - last_frame > max_frame_gap) break;
                    last_frame = frame;
                    ++kk;
                }
            }

            double pooled_bkg = 0.0;
            int n_pool = 0;
            for (size_t m = i; m < kk; ++m) {
                const float b = partials[ev[m]].r->bkg;
                if (std::isfinite(b)) { pooled_bkg += b; ++n_pool; }
            }
            pooled_bkg = n_pool > 0 ? pooled_bkg / n_pool : 0.0;
            auto pooled_I = [&](const Reflection &r2) {
                const double n_bkg = std::max(0.0, static_cast<double>(r2.sigma) * r2.sigma - r2.I)
                                     / std::max(r2.bkg, 1.0f);
                return static_cast<double>(r2.I) + n_bkg * (static_cast<double>(r2.bkg) - pooled_bkg);
            };

            double sum_w = 0.0, sum_wI = 0.0, sum_partiality = 0.0;
            float d = NAN;
            int peak_outcome = partials[ev[i]].frame;
            float peak_frame = partials[ev[i]].r->image_number;
            float peak_px = partials[ev[i]].r->predicted_x, peak_py = partials[ev[i]].r->predicted_y;
            float peak_partiality = -1.0f;
            const uint8_t unscaled = Unscaled(*partials[ev[i]].r);
            uint8_t flags = 0;
            for (size_t m = i; m < kk; ++m) flags |= ClippedFlags(*partials[ev[m]].r);
            // A saturated pixel anywhere in the rocking curve means its brightest part was not measured:
            // the event is not a measurement of the reflection, and summing what is left - or scaling
            // the flanks up by the partiality model - reads it 2-3x low. Dropped whole, as XDS drops an
            // overloaded reflection.
            if (flags & OBS_OVERLOADED) {
                ++n_overloaded;
                i = kk;
                continue;
            }
            const bool clipped = flags & OBS_CLIPPED;
            for (size_t m = i; m < kk; ++m) {
                const PartialObs &p2 = partials[ev[m]];
                const Reflection &r2 = *p2.r;
                const double sigma_corr = static_cast<double>(r2.sigma) * p2.corr;
                const double w = 1.0 / (sigma_corr * sigma_corr);
                sum_w += w;
                sum_wI += w * pooled_I(r2) * p2.corr;
                sum_partiality += p2.partiality;
                if (p2.partiality > peak_partiality) {
                    peak_partiality = p2.partiality;
                    peak_outcome = p2.frame;
                    peak_frame = r2.image_number;
                    peak_px = r2.predicted_x; peak_py = r2.predicted_y;
                }
                if (!std::isfinite(d) && std::isfinite(r2.d) && r2.d > 0.0f) d = r2.d;
            }
            double F = sum_wI / sum_w;

            // The full's variance as a function of intensity, var(I) = var_bkg_full + slope*I, so the
            // merge can rebuild it at the reflection's mean instead of at this event's own answer.
            double sum_wb = 0.0, sum_cwb = 0.0;
            for (int iter = 0; iter < 3; ++iter) {
                sum_w = 0.0; sum_wI = 0.0; sum_wb = 0.0; sum_cwb = 0.0;
                for (size_t m = i; m < kk; ++m) {
                    const Reflection &r2 = *partials[ev[m]].r;
                    const double corr = partials[ev[m]].corr;
                    const double I_corr = pooled_I(r2) * corr;
                    const double sigma_corr = static_cast<double>(r2.sigma) * corr;
                    // The non-signal variance as the integrator measured it, which is where it belongs:
                    // the box sum knows it directly and the profile fit knows the variance of its own
                    // fit, and neither is recoverable here once a sigma has been floored.
                    const double bkg_var = corr * corr * static_cast<double>(r2.var_bkg);
                    const double a_var = bkg_var > 0.0 ? bkg_var : sigma_corr * sigma_corr;
                    double var = a_var + corr * std::max(0.0, F);
                    const double w = 1.0 / var;
                    sum_w += w;
                    sum_wI += w * I_corr;
                    sum_wb += 1.0 / a_var;
                    sum_cwb += corr / (a_var * a_var);
                }
                F = sum_wI / sum_w;
            }
            const double var_bkg_full = 1.0 / sum_wb;

            const int n_frames_event = static_cast<int>(kk - i);
            i = kk;

            if (sum_w <= 0.0 || sum_partiality < min_partiality || sum_partiality < min_captured_fraction)
                continue;

            double sigma_full = 1.0 / std::sqrt(sum_w);
            const double capture = capture_uncertainty_coeff * (1.0 - std::min(1.0, sum_partiality));
            if (capture_uncertainty_coeff > 0.0) {
                const double extra = capture * std::max(0.0, F);
                sigma_full = std::sqrt(sigma_full * sigma_full + extra * extra);
            }

            Obs full{};
            full.h = rawrun_h[r]; full.k = rawrun_k[r]; full.l = rawrun_l[r];
            full.I = static_cast<float>(F);
            full.sigma = static_cast<float>(sigma_full);
            full.var_bkg = static_cast<float>(var_bkg_full);
            full.var_per_I = static_cast<float>(var_bkg_full * var_bkg_full * sum_cwb);
            full.capture = static_cast<float>(capture);
            full.d = d;
            full.prescaling_corr = 1.0f;
            full.partiality = 1.0f;
            full.corr = 1.0f;
            full.image_number = peak_frame;
            full.px = peak_px; full.py = peak_py;
            full.frame = peak_outcome;
            full.unscaled = unscaled;
            full.clipped = clipped ? 1 : 0;
            full.group = group;   // the raw hkl's ASU group for the current space group (<0 = absent)
            out.push_back(full);

            if (dump != nullptr)
                *dump << full.h << ' ' << full.k << ' ' << full.l << ' ' << full.I << ' '
                      << full.sigma << ' ' << d << ' ' << n_frames_event << ' ' << sum_partiality << ' '
                      << static_cast<int>(peak_frame) << ' ' << full.px << ' ' << full.py << '\n';
        }
        return ev.size();
    };

    size_t n_used = 0;
    std::vector<std::vector<Obs>> part;   // the fulls of consecutive runs, in run order

    // No runs at all (a lattice that integrated nothing) takes the serial path too: the chunking below
    // divides by the number of threads it would use, which is then 0.
    if (observation_dump || nthreads <= 1 || n_run == 0) {
        // Serial (diagnostic dump needs a single writer).
        std::ostringstream dump;
        if (observation_dump) {
            // Columns are enough to rescale/merge the combined fulls in an external program: peak_frame
            // is a per-full batch (ZD) and px/py the predicted detector position (XD/YD).
            dump << "# h k l I sigma d n_frames captured_fraction peak_frame px py\n";
        }
        part.resize(1);
        part[0].reserve(n_run);
        for (int r = 0; r < n_run; ++r)
            n_used += process_rawrun(r, part[0], observation_dump ? &dump : nullptr, fulls_dropped_overloaded);
        if (observation_dump)
            observation_dump(dump.str());
    } else {
        // Parallel over contiguous rawrun chunks; the per-thread fulls are taken in run order below, so
        // the result is deterministic.
        const int nt = static_cast<int>(std::min(nthreads, static_cast<size_t>(n_run)));
        const int chunk = (n_run + nt - 1) / nt;
        part.resize(nt);
        std::vector<size_t> used(nt, 0);
        std::vector<int64_t> overloaded(nt, 0);
        std::vector<std::future<void>> futures;
        futures.reserve(nt);
        for (int t = 0; t < nt; ++t) {
            const int r0 = t * chunk, r1 = std::min(n_run, r0 + chunk);
            if (r0 >= r1) break;
            futures.emplace_back(std::async(std::launch::async, [&, t, r0, r1] {
                RestoreThreadAffinity();   // not the engine's node (see IngestHost)
                part[t].reserve(r1 - r0);
                for (int r = r0; r < r1; ++r) used[t] += process_rawrun(r, part[t], nullptr, overloaded[t]);
            }));
        }
        for (auto &f : futures) f.get();
        for (int t = 0; t < nt; ++t) {
            n_used += used[t]; fulls_dropped_overloaded += overloaded[t];
        }
    }

    LayOutFulls(part);
    logger->Info("3D combine: {} fulls from {} partials, {} rocking events dropped for a saturated pixel",
                fulls.size(), n_used, fulls_dropped_overloaded);
}

void RotationScaleMerge::BuildFullsGroupCSR(int n_groups) {
    // Each group's fulls in index order. (group, index) is a total order, so the sort on all threads
    // returns the one sequence the serial counting sort filled.
    const int nf = static_cast<int>(fulls.size());
    const std::vector<int32_t> grouped = KeptIndices(nf, nthreads, [&](int i) { return fulls[i].group >= 0; });
    const int n = static_cast<int>(grouped.size());
    std::vector<std::pair<int32_t, int32_t>> key(n);
    ParallelChunks(n, ThreadsForWork(key.size(), nthreads), [&](int lo, int hi) {
        for (int j = lo; j < hi; ++j) key[j] = {fulls[grouped[j]].group, grouped[j]};
    });
    ParallelSort(key.begin(), key.end(), nthreads, std::less<std::pair<int32_t, int32_t>>());
    fulls_group_start.resize(n_groups + 1);
    fulls_group_perm.resize(n);
    // Group g starts where the first key of a group >= g sits, so a group's start is written by the key
    // that opens it, together with the empty groups just below it.
    ParallelChunks(n, ThreadsForWork(key.size(), nthreads), [&](int lo, int hi) {
        for (int j = lo; j < hi; ++j) {
            fulls_group_perm[j] = key[j].second;
            const int g = key[j].first;
            if (j > 0 && key[j - 1].first == g) continue;
            for (int e = j > 0 ? key[j - 1].first + 1 : 0; e <= g; ++e) fulls_group_start[e] = j;
        }
    });
    for (int e = n > 0 ? key[n - 1].first + 1 : 0; e <= n_groups; ++e) fulls_group_start[e] = n;
}

void RotationScaleMerge::LayOutFulls(const std::vector<std::vector<Obs>> &part) {
    // The fulls stay in the order the combine emitted them - raw hkl run by run, each run's events in
    // frame order - which is the order the device's combine emits them in, so that every walk over the
    // fulls in index order (the group CSR, the Wilson test's ties, the SHELX file) is the same walk on
    // both. The scale-fulls step slices them per frame through a permutation instead, each frame's fulls
    // in index order: a counting sort, as the device's stable sort (BuildFullsCSRs) lists them.
    std::vector<size_t> part_start(part.size() + 1, 0);
    for (size_t t = 0; t < part.size(); ++t) part_start[t + 1] = part_start[t] + part[t].size();
    const int nf = static_cast<int>(part_start.back());
    fulls.resize(nf);
    ParallelFor(static_cast<int>(part.size()), nthreads, [&](int t) {
        std::copy(part[t].begin(), part[t].end(), fulls.begin() + part_start[t]);
    });
    fulls_frame_count.assign(n_frames, 0);
    for (int i = 0; i < nf; ++i) ++fulls_frame_count[fulls[i].frame];
    fulls_frame_start.assign(n_frames, 0);
    for (int f = 1; f < n_frames; ++f) fulls_frame_start[f] = fulls_frame_start[f - 1] + fulls_frame_count[f - 1];
    fulls_frame_perm.resize(nf);
    std::vector<int32_t> at = fulls_frame_start;
    for (int i = 0; i < nf; ++i) fulls_frame_perm[at[fulls[i].frame]++] = i;
}

void RotationScaleMerge::ComputePerFrameCC(const std::vector<double> &partial_group_mean,
                                           std::vector<double> &cc, std::vector<int64_t> &cc_n) const {
    // Per-frame CC vs the merged reference (CalculateGlobalCC), computed once now (not every iteration).
    cc.assign(n_frames, NAN);
    cc_n.assign(n_frames, 0);
    ParallelFor(n_frames, nthreads, [&](int f) {
        double sx = 0, sy = 0, sx2 = 0, sy2 = 0, sxy = 0;
        size_t n = 0;
        const int lo = frame_start[f], hi = frame_start[f] + frame_count[f];
        for (int i = lo; i < hi; ++i) {
            const PartialObs &o = partials[i];
            const Reflection &r = *o.r;
            const int g = partial_group[i];
            if (Unscaled(r)) continue;
            if (g < 0) continue;
            if (o.partiality < min_partiality) continue;
            if (!std::isfinite(r.I) || !std::isfinite(o.corr) || o.corr <= 0.0f) continue;
            if (!std::isfinite(r.sigma) || r.sigma <= 0.0f) continue;
            const double mean = partial_group_mean[g];
            if (!std::isfinite(mean)) continue;
            const double img = static_cast<double>(r.I) * o.corr;
            sx += img; sy += mean; sx2 += img * img; sy2 += mean * mean; sxy += img * mean;
            ++n;
        }
        if (n < MIN_REFLECTIONS) return;
        const double nd = static_cast<double>(n);
        const double cov = sxy - sx * sy / nd;
        const double vx = sx2 - sx * sx / nd;
        const double vy = sy2 - sy * sy / nd;
        if (vx > 0.0 && vy > 0.0) { cc[f] = cov / std::sqrt(vx * vy); cc_n[f] = static_cast<int64_t>(n); }
    });
}

// Write the per-frame G / CC / mosaicity (from the given g and cc/cc_n) back onto the partials for the offline
// per-image scaling table. cc/cc_n are computed on the host (ComputePerFrameCC) or GPU (ComputePartialCC).
void RotationScaleMerge::FinalizePerFrameScale(const std::vector<double> &g, const std::vector<double> &cc,
                                               const std::vector<int64_t> &cc_n,
                                               const std::vector<uint8_t> &frame_scaled) {
    for (int f = 0; f < n_frames; ++f) {
        auto &o = partials_out[f];
        if (frame_scaled[f]) {
            // The exported table is the scale actually applied, so put the flux back on top of the
            // residual G that was fitted after it was divided out.
            o.image_scale_g = static_cast<float>(g[f] * frame_flux[f]);
            // Only a mosaicity that was measured: the outcomes are what the engine ingests again after taking a
            // stretch out (TakenOut), and the default written onto frames that had none had the partiality of
            // every partial recomputed from it there - on outcomes whose partialities were never meant to be.
            if (f < static_cast<int>(mos_smooth.size()) && std::isfinite(mos_smooth[f]))
                o.mosaicity_deg = mos_smooth[f];
            if (std::isfinite(cc[f])) { o.image_scale_cc = static_cast<float>(cc[f]); o.image_scale_cc_n = cc_n[f]; }
            else { o.image_scale_cc.reset(); o.image_scale_cc_n.reset(); }
        } else {
            o.image_scale_g.reset();
            o.image_scale_cc.reset();
            o.image_scale_cc_n.reset();
            o.mosaicity_deg.reset();
        }
        o.image_scale_wedge_deg.reset();
    }
}

namespace {
    // Possible unique reflections per shell for the completeness column - mirrors CalcPossibleReflections.
    // gemmi::for_all_reflections is inlined here rather than called: it visits every point of the
    // (2h+1)(2k+1)(2l+1) box, which is tens of millions on a large cell at high resolution, and building
    // a Miller vector of the survivors first is that many more megabytes for a column of ten integers.
    // Inlined, the h planes are independent, so one thread takes each and they are summed back in h
    // order - integer addition, so the counts are the serial ones whatever the split.
    void PossiblePerShell(const gemmi::SpaceGroup &sg, const UnitCell &cell, double d_min, double d_max,
                          const ResolutionShells &shells, bool merge_friedel, std::vector<int> &possible,
                          size_t nthreads) {
        const gemmi::UnitCell gemmi_cell = cell;
        const gemmi::GroupOps gops = sg.operations();
        const gemmi::ReciprocalAsu asu(&sg);
        const gemmi::Miller lim = gemmi_cell.get_hkl_limits(d_min);
        const double inv_dmin2 = 1.0 / (d_min * d_min);
        const double inv_dmax2 = d_max > 0 ? 1.0 / (d_max * d_max) : 0.0;
        CrystalLattice lattice(cell);
        const auto astar = lattice.Astar(), bstar = lattice.Bstar(), cstar = lattice.Cstar();
        const int n_shells = static_cast<int>(possible.size());
        const int n_h = 2 * lim[0] + 1;
        std::vector<std::vector<int>> per_h(n_h, std::vector<int>(n_shells, 0));
        ParallelFor(n_h, std::min<size_t>(nthreads, n_h), [&](int h_index) {
            std::vector<int> &p = per_h[h_index];
            gemmi::Miller hkl;
            hkl[0] = -lim[0] + h_index;
            for (hkl[1] = -lim[1]; hkl[1] <= lim[1]; ++hkl[1])
                for (hkl[2] = -lim[2]; hkl[2] <= lim[2]; ++hkl[2]) {
                    if (!asu.is_in(hkl)) continue;
                    const double inv_d2 = gemmi_cell.calculate_1_d2(hkl);
                    if (!(inv_d2 <= inv_dmin2 && inv_d2 > inv_dmax2)) continue;
                    if (gops.is_systematically_absent(hkl)) continue;
                    const auto q = hkl[0] * astar + hkl[1] * bstar + hkl[2] * cstar;
                    const auto qlen = q.Length();
                    if (qlen < 1e-6) continue;
                    const auto shell = shells.GetShell(1.0 / qlen);
                    if (!shell.has_value()) continue;
                    const int sh = *shell;
                    if (sh >= 0 && sh < n_shells)
                        p[sh] += (merge_friedel || gops.is_reflection_centric(hkl)) ? 1 : 2;
                }
        });
        for (const auto &p : per_h)
            for (int sh = 0; sh < n_shells; ++sh) possible[sh] += p[sh];
    }
}

RotationScaleMerge::Result RotationScaleMerge::MergeAndStats(int n_groups, bool for_search,
                                                            bool fulls_resident, bool full_stats) {
    MergeCore(n_groups, for_search, fulls_resident, full_stats);
    return MergeOutputs(n_groups, full_stats);
}

bool RotationScaleMerge::MergeCoreReusable(bool for_search, bool fulls_resident) const {
    bool use_gpu_merge = false;
#ifdef JFJOCH_USE_CUDA
    use_gpu_merge = fulls_resident && !fulls.empty();
#endif
    if (!merge_core.kept || merge_core.for_search != for_search || merge_core.use_gpu_merge != use_gpu_merge
        || merge_fields.corr.size() != fulls.size())
        return false;
    // The bits, not ==: a NaN corr is the same corr to the merge.
    for (size_t i = 0; i < fulls.size(); ++i)
        if (std::memcmp(&merge_fields.corr[i], &fulls[i].corr, sizeof(float)) != 0)
            return false;
    return true;
}

// A full's counting variance at intensity I_for_b. Its own sigma carries its own Poisson fluctuation:
// a full that came out low has a smaller sigma, so 1/sigma^2 weights it up and the merged mean drifts
// below <I>. Rebuild the variance at the reflection's EXPECTED intensity - var_bkg + var_per_I*<I>,
// the linear model the combine measured - so the weight no longer knows this full's own fluctuation.
// Mirrors MergeOnTheFly::CorrectedSigma on the stills path. The error model is fitted on this same
// variance, so that its a scales what the merge applies it to. An event that caught only part of its
// rocking curve carries its capture uncertainty too (Obs::capture), at the same expected intensity:
// left out, a full extrapolated from three quarters of its curve merged at the weight of a whole one.
double RotationScaleMerge::CountingVariance(const Obs &o, double I_for_b, double own_s2) {
    const double I_exp = std::max(0.0, I_for_b);
    const double base = static_cast<double>(o.corr) * o.corr * o.var_bkg
                        + static_cast<double>(o.corr) * o.var_per_I * I_exp
                        + static_cast<double>(o.capture) * o.capture * I_exp * I_exp;
    return base > 0.0 ? base : own_s2;
}

// The b of the error model an observation is under: its segment's where there are segments.
double RotationScaleMerge::ModelB(const Obs &o) const {
    return segments.empty() ? merge_core.error_model_b : merge_core.segment_b[frame_segment[o.frame]];
}

// The full's sigma under the error model, with the variance evaluated at intensity I_for_b.
float RotationScaleMerge::ModelSigma(const Obs &o, double I_for_b, float sigma_corr) const {
    const MergeCoreState &c = merge_core;
    if (!c.error_model_active) return sigma_corr;
    const double a_var = CountingVariance(o, I_for_b, static_cast<double>(sigma_corr) * sigma_corr);
    const double a = segments.empty() ? c.error_model_a : c.segment_a[frame_segment[o.frame]];
    const double b = ModelB(o);
    const double v = a * a_var + (b * I_for_b) * (b * I_for_b);
    return v > 0.0 ? static_cast<float>(std::sqrt(v)) : sigma_corr;
}

float RotationScaleMerge::CorrectedSigma(const Obs &o, float I_corr, float sigma_corr) const {
    const double m = merge_core.em_mean[o.group];
    return ModelSigma(o, std::isfinite(m) ? m : I_corr, sigma_corr);
}

// Fit (a, b) to a pool of samples (ErrorModel.h), on the device where the merge is - the same fit to
// rounding (ErrorModelGPU.h).
void RotationScaleMerge::FitMergeErrorModel(const std::vector<Sample> &pool) {
    MergeCoreState &c = merge_core;
    ErrorModelFit fit;
    bool did_gpu_fit = false;
#ifdef JFJOCH_USE_CUDA
    if (c.use_gpu_merge) {
        fit = FitErrorModelGPU(pool);
        did_gpu_fit = true;
    }
#endif
    if (!did_gpu_fit) {
        fit = FitErrorModel(pool, em_fit_pool, nthreads);
        // A copy of the pool, read by nothing after the fit: kept to the end of the merge, it sat on the
        // merge's peak beside everything made after it.
        Free(em_fit_pool);
    }
    if (!fit.active) return;
    c.error_model_a = fit.a;
    c.error_model_b = std::sqrt(fit.b2);
    c.error_model_b_unmeasured = !fit.b_measured;
    c.error_model_b_resolved = fit.b_resolved;
    c.error_model_a_at_bound = fit.a_at_bound;
    c.error_model_active = true;
    c.chi2_pool = &pool; c.chi2_a = fit.a; c.chi2_b2 = fit.b2;
}

void RotationScaleMerge::MergeCore(int n_groups, bool for_search, bool fulls_resident, bool full_stats) {
    ++run_counts.merges;
    // A full is usable for the merge / error model if it passes AddImage's filters (with the current
    // ice context).
    auto usable_merge = [&](const Obs &o) {
        return UsableFull(o) && !(for_search && o.unscaled);
    };

    // Everything below that MergeOutputs reads lives in merge_core; a merge starts from none of it.
    MergeCoreState &core = merge_core;
    core = MergeCoreState{};
    core.for_search = for_search;
    // Kept whole for a final merge on the same corr where this merge is not one itself (see MergeOutputs).
    core.kept = !full_stats && !for_search;

    // The em-stats / samples / merge-accumulate / R_meas reductions run on the resident, scaled fulls
    // (their group CSR is still on the device from scale-fulls) when fulls_resident; the host keeps the
    // I2-sort, the (a,b) fit, the export and the statistics. Outlier rejection runs on the device too,
    // and MergeAccum hands the per-full flags back so the host-side reductions see the same rejections.
    bool &use_gpu_merge = core.use_gpu_merge;
#ifdef JFJOCH_USE_CUDA
    use_gpu_merge = fulls_resident && !fulls.empty();
#endif

    // The serial host walks below - the outlier-rejection medians, the ISa asymptote, the compaction of
    // the device's error-model samples - read four or five fields of an eighty-byte record, so each of
    // them dragged the whole fulls array through the cache to touch twenty bytes an observation. Pull
    // those fields out once, on all threads, and let the walks run over flat arrays instead.
    std::unique_ptr<TimingMark> sub_mark;
    auto sub = [&](const char *n) { sub_mark.reset(); sub_mark = std::make_unique<TimingMark>(*logger, std::string("rsm/m ") + n); };
    sub("fields+hands");
    const int n_full = static_cast<int>(fulls.size());
    MergeFields &mf = merge_fields;
    mf.Resize(n_full);
    ParallelChunks(n_full, ThreadsForWork(fulls.size(), nthreads), [&](int lo, int hi) {
        for (int i = lo; i < hi; ++i) {
            const Obs &o = fulls[i];
            mf.group[i] = usable_merge(o) ? o.group : -1;
            mf.I[i] = o.I; mf.sigma[i] = o.sigma; mf.corr[i] = o.corr; mf.d[i] = o.d;
        }
    });

    // ---- The Bijvoet hand of every full, and which groups hold two of them. ----
    // Every DECISION a rotation run takes is made with Friedel's law on (see the Rugnux constructor),
    // but two estimators inside the merge are formed on the HAND instead: the error model below, and
    // the outlier test after it. The scatter of a pooled Friedel pair contains the anomalous
    // difference, so an error model fitted on it books that difference as instrument error - measured
    // on a native-sulfur set at 6 keV, sqrt(ab) reads 0.0491 against 0.0450 fitted on the hands, an
    // absorbed 2.0% and ISa 9% low. A hand's own scatter never contains dI, whatever its size, so this
    // needs no "is the signal strong?" gate and is right in either mode.
    // Following Beilsten-Edmands et al. (2020) Acta Cryst. D76, 385-399, whose error model is fitted on
    // a Friedel-separated table unconditionally.
    // A centric has I(+) = I(-) by symmetry and nothing to split; a merge that already separates the
    // hands has its group AS the hand, and splits nothing.
    std::vector<uint8_t> obs_hand(fulls.size(), 0);        // per-full, 0 = I(+), 1 = I(-)
    std::vector<uint8_t> group_has_hands(n_groups, 0);
    if (merge_friedel) {
        const HKLKeyGenerator anom_keygen(/*merge_friedel=*/false, Group());
        const gemmi::GroupOps gops = Group().operations();
        ParallelChunks(n_groups, ThreadsForWork(n_groups, nthreads), [&](int lo, int hi) {
            for (int g = lo; g < hi; ++g)
                group_has_hands[g] = gops.is_reflection_centric(
                        gemmi::Op::Miller{group_h[g], group_k[g], group_l[g]}) ? 0 : 1;
        });
        ParallelChunks(n_full, ThreadsForWork(fulls.size(), nthreads), [&](int lo, int hi) {
            for (int i = lo; i < hi; ++i) {
                const Obs &o = fulls[i];
                obs_hand[i] = anom_keygen(o.h, o.k, o.l).plus ? 0 : 1;
            }
        });
    }

    // ---- Error model: fit dev2 = a*sigma^2 + b^2*<I>^2 from symmetry-equivalent scatter. ----
    std::vector<double> &em_mean = core.em_mean;
    em_mean.assign(n_groups, NAN);
    std::vector<float> reject_median(n_groups, NAN);
    double reject_log_sd = NAN;   // the measured multiplicative spread the outlier band uses (OutlierBand.h)
    std::vector<float> reject_var_add;       // per group: the shell's measured share of dI^2/4
    const double &error_model_a = core.error_model_a, &error_model_b = core.error_model_b;
    const bool &error_model_active = core.error_model_active;
    // What the reported chi2 is taken from (MergeOutputs): the pool the LAST successful fit was handed,
    // with that fit's own a and b^2 (core.chi2_pool, chi2_a, chi2_b2). FitErrorModel works on a
    // partitioned copy of its pool and a median does not depend on the order, so the copy is not the
    // thing to keep; b^2 is the fit's own because error_model_b is its square root and squaring it back
    // up is not the same number.
    std::vector<Sample> &samples = em_samples;
    std::vector<ErrorModelBinned> &fit_scratch = em_fit_pool;
    // Several sweeps merged as one (segments): each its own error model, fitted on its own observations'
    // scatter about the joint means, as XSCALE gives every data set its own - one poor sweep must not
    // inflate the sigmas of the others, nor a good one shrink a poor one's. A segment too thin for a fit of
    // its own keeps the joint one. sample_segment: each sample's segment, beside `samples`.
    std::vector<int32_t> sample_segment;
    std::vector<double> &segment_a = core.segment_a, &segment_b = core.segment_b;
    segment_a.assign(segments.size(), 1.0);
    segment_b.assign(segments.size(), 0.0);
    auto fit_segment_models = [&](const std::vector<Sample> &pool, const std::vector<int32_t> &pool_segment) {
        std::vector<Sample> own;
        for (size_t k = 0; k < segments.size(); ++k) {
            own.clear();
            for (size_t j = 0; j < pool.size(); ++j)
                if (pool_segment[j] == static_cast<int32_t>(k)) own.push_back(pool[j]);
            const ErrorModelFit fit = FitErrorModel(own, fit_scratch, nthreads);
            segment_a[k] = fit.active ? fit.a : error_model_a;
            segment_b[k] = fit.active ? std::sqrt(fit.b2) : error_model_b;
            segment_results[k].isa = fit.active && fit.b_resolved ? ToXdsErrorModel(fit.a, std::sqrt(fit.b2)).isa : NAN;
        }
        Free(fit_scratch);
    };
    // Friedel pair of each group when the hands are merged separately (-A); filled with the medians below.
    std::vector<int32_t> pair_of_group;
    sub("em samples");
    {
        std::vector<int32_t> cnt(n_groups, 0);   // per-group usable count (both paths; feeds reject-median)
        bool did_gpu = false;
#ifdef JFJOCH_USE_CUDA
        if (use_gpu_merge) {
            gpu_->MergeEmSamples(for_search, min_partiality,
                                 merge_friedel ? obs_hand.data() : nullptr,
                                 merge_friedel ? group_has_hands.data() : nullptr,
                                 em_mean.data(), cnt.data(), samples);
            did_gpu = true;
        }
#endif
        if (!did_gpu) {
            // Per-group inverse-variance mean over usable fulls (>=2 obs), and the leverage-corrected
            // samples - the samples about the HAND's own mean where the hand has two of its own, about
            // the pooled pair where it has not (see obs_hand above). The pooled mean itself is not
            // touched: em_mean is what the merge weights read, and only the (a,b) fit moves.
            std::vector<double> sw(n_groups, 0.0), swI(n_groups, 0.0);
            const size_t n_hand = merge_friedel ? 2 * static_cast<size_t>(n_groups) : 0;
            std::vector<double> swh(n_hand, 0.0), swIh(n_hand, 0.0);
            std::vector<int32_t> cnth(n_hand, 0);
            // The threads split the GROUPS (mf.group is usable_merge's verdict), each walking a group's
            // fulls over the group CSR, so every group is still summed in index order.
            ParallelBlocks(n_groups, nthreads, [&](int, int g0, int g1) {
                for (int g = g0; g < g1; ++g) {
                    for (int p = fulls_group_start[g]; p < fulls_group_start[g + 1]; ++p) {
                        const int i = fulls_group_perm[p];
                        if (mf.group[i] != g) continue;
                        const Obs &o = fulls[i];
                        const double sigma_corr = static_cast<double>(o.sigma) * o.corr;
                        const double w = 1.0 / (sigma_corr * sigma_corr);
                        const double wI = w * (static_cast<double>(o.I) * o.corr);
                        sw[g] += w; swI[g] += wI; cnt[g]++;
                        if (n_hand && group_has_hands[g]) {
                            const size_t s = 2 * static_cast<size_t>(g) + obs_hand[i];
                            swh[s] += w; swIh[s] += wI; cnth[s]++;
                        }
                    }
                }
            }, 512);
            for (int g = 0; g < n_groups; ++g)
                if (cnt[g] >= 2 && sw[g] > 0.0) em_mean[g] = swI[g] / sw[g];

            // One sample per full that gives one, in index order: which fulls those are, then each one's
            // sample on its own - on all threads.
            auto sample_of = [&](int i, Sample &out) {
                const int g = mf.group[i];   // usable_merge
                if (g < 0 || cnt[g] < 2) return false;
                const Obs &o = fulls[i];
                const size_t s = n_hand ? 2 * static_cast<size_t>(g) + obs_hand[i] : 0;
                const bool on_hand = n_hand && group_has_hands[g] && cnth[s] >= 2 && swh[s] > 0.0;
                const double mean = on_hand ? swIh[s] / swh[s] : em_mean[g];
                if (!std::isfinite(mean)) return false;
                const double sigma_corr = static_cast<double>(o.sigma) * o.corr;
                const double s2 = sigma_corr * sigma_corr;
                const double w = 1.0 / s2;
                const double factor = 1.0 - w / (on_hand ? swh[s] : sw[g]);
                if (factor < 0.05) return false;
                const double resid = static_cast<double>(o.I) * o.corr - mean;
                out = {CountingVariance(o, em_mean[g], s2), mean * mean, resid * resid / factor, o.d, g};
                return true;
            };
            const std::vector<int32_t> sampled = KeptIndices(n_full, nthreads, [&](int i) {
                Sample unused;
                return sample_of(i, unused);
            });
            samples.resize(sampled.size());
            ParallelChunks(static_cast<int>(sampled.size()), ThreadsForWork(sampled.size(), nthreads),
                           [&](int lo, int hi) {
                for (int j = lo; j < hi; ++j) sample_of(sampled[j], samples[j]);
            });
            if (!segments.empty()) {
                sample_segment.resize(sampled.size());
                for (size_t j = 0; j < sampled.size(); ++j)
                    sample_segment[j] = frame_segment[fulls[sampled[j]].frame];
            }
        }

        // Per-group outlier-rejection median of I*corr (host both paths - a per-group median is awkward on
        // the GPU; cheap here, cnt >= 3 filter from the em pass). Fed to the merge accumulate.
        sub("reject medians");
        if (reject_outliers) {
            // One flat array with a per-group span, not a vector per group: n_groups is over a million
            // on a P1 pass, so a vector each is a million allocations, their growth, and a million frees
            // - five times a run. A median is the k-th smallest of a multiset and does not care how the
            // multiset was laid out, so this is the same number.
            // cnt[g] IS how many usable fulls group g has - the pass above counted exactly the ones
            // this walk would - so the spans come straight off it and the first of the two walks over
            // every full disappears.
            // THREE, not two. At multiplicity two the median IS one of the two observations, so it
            // is immune to its own test by construction and only the other one can be rejected -
            // against its OWN sigma. On a decaying crystal that pairs one live observation with one
            // dead one, and wherever a dead-frame noise excursion is the larger of the pair the
            // median becomes the noise and the LIVE observation is the one deleted. Measured on a
            // room-temperature sweep at multiplicity 1.96: 92% of rejected observations came from
            // the live half against a 60% baseline, and correlation with an external reference merge
            // fell from 0.966 to 0.845 overall and from 0.876 to 0.265 in the outer shell. The
            // threshold is not the problem - 12 sigma rejects 1.35% of observations and gives the
            // same answer as 6 sigma - the rule is, and it only has a defined median from three.
            // Groups below the cut keep a NaN median and the test below skips them.
            //
            // With the Friedel mates merged separately (-A) a hand below three borrows its MATE's
            // observations: I(+) and I(-) differ by the anomalous signal, a few percent of I and far
            // inside a six-sigma test, so together they are a median the hand alone does not have. Without
            // it a P1 anomalous merge sits at about two observations a hand and nothing is tested: one
            // observation a hundred times its partner's intensity (300 sigma apart) then survived into
            // the merge and took a whole CC1/2 bin, and the cut with it, from 0.80 to 0.18. A hand with
            // three of its own keeps its own median, as before. Median set g is group g's own; median
            // set n_groups + p is Friedel pair p's, filled only where a hand of p needs it.
            std::vector<uint8_t> pair_needed;
            if (!merge_friedel) {
                const HKLKeyGenerator anom_keygen(/*merge_friedel=*/false, Group());
                std::unordered_map<uint64_t, int32_t> pair_id;
                pair_id.reserve(static_cast<size_t>(n_groups) + 1);
                pair_of_group.resize(n_groups);
                for (int g = 0; g < n_groups; ++g) {
                    const HKLKey gk = anom_keygen(group_h[g], group_k[g], group_l[g]);
                    const uint64_t key = HKLKey{gk.h, gk.k, gk.l, true}.pack();
                    pair_of_group[g] = pair_id.emplace(key, static_cast<int32_t>(pair_id.size())).first->second;
                }
                std::vector<int32_t> pair_cnt(pair_id.size(), 0);
                for (int g = 0; g < n_groups; ++g) pair_cnt[pair_of_group[g]] += cnt[g];
                pair_needed.assign(pair_id.size(), 0);
                for (int g = 0; g < n_groups; ++g)
                    if (cnt[g] > 0 && cnt[g] < 3 && pair_cnt[pair_of_group[g]] >= 3)
                        pair_needed[pair_of_group[g]] = 1;
            }
            const int n_sets = n_groups + static_cast<int>(pair_needed.size());
            std::vector<int32_t> set_cnt(n_sets, 0);
            for (int g = 0; g < n_groups; ++g) {
                if (cnt[g] >= 3) set_cnt[g] = cnt[g];
                if (!pair_needed.empty() && pair_needed[pair_of_group[g]])
                    set_cnt[n_groups + pair_of_group[g]] += cnt[g];
            }
            std::vector<int32_t> start(n_sets + 1, 0);
            for (int t = 0; t < n_sets; ++t)
                start[t + 1] = start[t] + set_cnt[t];
            // Inverse-variance WEIGHTED median: a frame the crystal barely diffracted on is scaled up by
            // 1/G together with its sigma, so a plain median lets two such observations outvote one
            // well-measured one - and the test below then rejects the well-measured one against its
            // own small sigma.
            // The weight is the counting variance at the reflection's EXPECTED intensity, as the merge
            // weights below take it, not at the observation's own: an observation's own Poisson variance
            // falls with its own intensity, so own-sigma weights hand the median to whichever equivalents
            // came out LOW. Measured on a strongly absorbing crystal, where a stretch of frames reads some
            // equivalents 10-100x down by their diffracted direction, that median sat on the absorbed
            // ones and the test then rejected 10% of the observations - every one of them a correct
            // measurement 3-20x above it (SHELXL R1 0.139 -> 0.116 with the expected-intensity weight).
            std::vector<std::pair<float, float>> iv(start[n_sets]);   // (I*corr, 1/counting variance)
            const auto iv_of = [&](int i, int g) {
                const double sc = static_cast<double>(mf.sigma[i]) * mf.corr[i];
                const double v_exp = CountingVariance(fulls[i], em_mean[g], sc * sc);
                return std::pair<float, float>{mf.I[i] * mf.corr[i],
                                               v_exp > 0.0 ? static_cast<float>(1.0 / v_exp) : 0.0f};
            };
            // A group's own set is its usable fulls in index order, which is its stretch of the group
            // CSR with the unusable ones left out - so the groups fill theirs side by side.
            ParallelBlocks(n_groups, nthreads, [&](int, int g0, int g1) {
                for (int g = g0; g < g1; ++g) {
                    if (cnt[g] < 3) continue;
                    int k = start[g];
                    for (int p = fulls_group_start[g]; p < fulls_group_start[g + 1]; ++p) {
                        const int i = fulls_group_perm[p];
                        if (mf.group[i] == g) iv[k++] = iv_of(i, g);
                    }
                }
            }, 512);
            if (!pair_needed.empty()) {
                std::vector<int32_t> fill(start.begin(), start.end() - 1);
                for (int i = 0; i < n_full; ++i) {
                    const int g = mf.group[i];
                    if (g >= 0 && pair_needed[pair_of_group[g]])
                        iv[fill[n_groups + pair_of_group[g]]++] = iv_of(i, g);
                }
            }
            std::vector<float> set_median(n_sets, NAN);
            ParallelChunks(n_sets, ThreadsForWork(iv.size(), nthreads), [&](int tlo, int thi) {
                for (int t = tlo; t < thi; ++t) {
                    const int lo = start[t], hi = start[t + 1];
                    if (lo == hi) continue;
                    std::sort(iv.begin() + lo, iv.begin() + hi);
                    double total = 0.0;
                    for (int j = lo; j < hi; ++j) total += iv[j].second;
                    double run = 0.0;
                    int j = lo;
                    for (; j < hi - 1; ++j) {
                        run += iv[j].second;
                        if (run >= 0.5 * total) break;
                    }
                    set_median[t] = iv[j].first;
                }
            });
            for (int g = 0; g < n_groups; ++g)
                reject_median[g] = cnt[g] >= 3 ? set_median[g]
                                 : !pair_needed.empty() ? set_median[n_groups + pair_of_group[g]] : NAN;

            // The spread of ln(I / median) the band's multiplicative part is drawn from: its weighted median
            // absolute value, the weight (<I>/sigma_counting)^2 so the fulls whose ratio counting noise does
            // not blur carry it. Measured here rather than taken from the error model's b, which is a
            // Gaussian width in I and grows with whatever tail the fulls have: a run with a population of
            // fulls lost to near zero fits b = 0.54 against a core spread of 0.25, and exp(6 b) then let
            // every high outlier of the weak reflections through.
            const auto lv_var = [&](int i) {
                const int g = mf.group[i];
                if (g < 0 || !std::isfinite(reject_median[g]) || !(reject_median[g] > 0.0f)
                    || !std::isfinite(em_mean[g]) || !(em_mean[g] > 0.0))
                    return 0.0;
                // The full that is its reflection's median deviates from it by zero whatever the spread is: at
                // multiplicity three that is a third of the weight, and the band came out half as wide.
                if (mf.I[i] * mf.corr[i] == reject_median[g]) return 0.0;
                const double I_corr = static_cast<double>(mf.I[i]) * mf.corr[i];
                const double sc = static_cast<double>(mf.sigma[i]) * mf.corr[i];
                const double var = CountingVariance(fulls[i], em_mean[g], sc * sc);
                return I_corr > 0.0 && var > 0.0 ? var : 0.0;
            };
            const std::vector<int32_t> lv_full = KeptIndices(n_full, nthreads, [&](int i) { return lv_var(i) > 0.0; });
            std::vector<std::pair<double, double>> lv(lv_full.size());
            ParallelChunks(static_cast<int>(lv.size()), ThreadsForWork(lv.size(), nthreads), [&](int lo, int hi) {
                for (int j = lo; j < hi; ++j) {
                    const int i = lv_full[j], g = mf.group[i];
                    const double I_corr = static_cast<double>(mf.I[i]) * mf.corr[i];
                    lv[j] = {std::fabs(std::log(I_corr / reject_median[g])), em_mean[g] * em_mean[g] / lv_var(i)};
                }
            });
            if (!lv.empty()) {
                // Two pairs that compare equal are the same two numbers, so every sort gives the same
                // sequence - the device's too - and the weighted median below is summed in it on any
                // thread count.
                bool did_gpu_sort = false;
#ifdef JFJOCH_USE_CUDA
                if (use_gpu_merge) {
                    SortPairsGPU(lv);
                    did_gpu_sort = true;
                }
#endif
                if (!did_gpu_sort)
                    ParallelSort(lv.begin(), lv.end(), nthreads, std::less<std::pair<double, double>>());
                double total = 0.0;
                for (const auto &[v, w] : lv) total += w;
                double run = 0.0;
                size_t j = 0;
                for (; j + 1 < lv.size(); ++j) {
                    run += lv[j].second;
                    if (run >= 0.5 * total) break;
                }
                reject_log_sd = 1.4826 * lv[j].first;
            }
        }
        sub("em fit");
        FitMergeErrorModel(samples);
        if (!segments.empty() && error_model_active)
            fit_segment_models(samples, sample_segment);
        sub("bijvoet excess");
    }

    // ---- What the pooled outlier test's tolerance gains from the shell's own Bijvoet variance. ----
    // An observation of one hand sits dI/2 from the pooled pair's mean, so its share of the pair's
    // anomalous variance is dI^2/4 and the cut becomes n * sqrt(sigma^2 + v_anom). That is the plain
    // n sigma where a shell has no anomalous signal, and widens by exactly the measured amount where
    // it has - no "is the signal strong?" gate. Without it a flat n-sigma test on a pooled pair
    // deletes a hand of every reflection whose |dI|/sigma(dI) exceeds n sqrt(m): S > 12 at
    // multiplicity 4, S > 24 at 16, which is nothing on native sulfur and the top of the difference
    // distribution on a Se-peak or derivative set - the reflections SHELXD ranks first.
    // The MEDIAN excess over the shell's pairs, not the mean: a mean would let one wild pair inflate
    // the very tolerance that is meant to test it. Measured on this pass, from the whole-mate
    // I(+)/I(-), with the error model's own sigmas - taking it from the previous pass
    // would make the written merge depend on how many merges the pipeline happened to run first.
    if (reject_outliers && error_model_active && merge_friedel && n_groups > 0) {
        // Per group: its d - its first usable full's (index order: the first of its CSR stretch) - and
        // the excess dI^2 - var(dI) of its two hands, NaN where it has not both; and the d range of the
        // fulls that entered a hand. On the device where the merge is, to the same bits.
        std::vector<float> group_d(n_groups, NAN);
        std::vector<double> group_excess(n_groups, NAN);
        float d_lo = INFINITY, d_hi = 0.0f;
        bool did_gpu_excess = false;
#ifdef JFJOCH_USE_CUDA
        if (use_gpu_merge) {
            gpu_->MergeBijvoetExcess(error_model_a, error_model_b, group_d.data(), group_excess.data(), d_lo, d_hi);
            did_gpu_excess = true;
        }
#endif
        if (!did_gpu_excess) {
            // The threads split the GROUPS, each walking a group's fulls over the group CSR, so each
            // (group, hand) is still summed over its fulls in index order.
            std::vector<float> t_lo(ReductionBlocks(n_groups, 512), INFINITY), t_hi(ReductionBlocks(n_groups, 512), 0.0f);
            ParallelBlocks(n_groups, nthreads, [&](int t, int g0, int g1) {
                for (int g = g0; g < g1; ++g) {
                    double sw_h[2] = {0.0, 0.0}, swI_h[2] = {0.0, 0.0};
                    bool first = true;
                    for (int p = fulls_group_start[g]; p < fulls_group_start[g + 1]; ++p) {
                        const int i = fulls_group_perm[p];
                        if (mf.group[i] != g) continue;
                        if (first) { group_d[g] = mf.d[i]; first = false; }
                        if (!group_has_hands[g]) continue;
                        const Obs &o = fulls[i];
                        const float I_corr = o.I * o.corr;
                        const float sigma_corr = CorrectedSigma(o, I_corr, o.sigma * o.corr);
                        if (!(sigma_corr > 0.0f) || !std::isfinite(sigma_corr)) continue;
                        const double w = 1.0 / (static_cast<double>(sigma_corr) * sigma_corr);
                        sw_h[obs_hand[i]] += w; swI_h[obs_hand[i]] += w * I_corr;
                        if (std::isfinite(mf.d[i]) && mf.d[i] > 0.0f) {
                            t_lo[t] = std::min(t_lo[t], mf.d[i]); t_hi[t] = std::max(t_hi[t], mf.d[i]);
                        }
                    }
                    if (sw_h[0] > 0.0 && sw_h[1] > 0.0 && std::isfinite(group_d[g])) {
                        const double di = swI_h[0] / sw_h[0] - swI_h[1] / sw_h[1];
                        group_excess[g] = di * di - (1.0 / sw_h[0] + 1.0 / sw_h[1]);
                    }
                }
            }, 512);
            d_lo = *std::min_element(t_lo.begin(), t_lo.end());
            d_hi = *std::max_element(t_hi.begin(), t_hi.end());
        }
        if (std::isfinite(d_lo) && d_hi > d_lo) {
            const ResolutionShells v_shells(d_lo * 0.999f, d_hi, report_shell_count);
            // The excess of each shell is only ever asked for its median, which does not depend on the
            // order the values were gathered in, so the groups gather theirs side by side.
            const int n_blk = ReductionBlocks(n_groups, 512);
            std::vector<std::vector<std::vector<double>>> blk_excess(
                    n_blk, std::vector<std::vector<double>>(report_shell_count));
            ParallelBlocks(n_groups, nthreads, [&](int b, int g0, int g1) {
                for (int g = g0; g < g1; ++g) {
                    if (std::isnan(group_excess[g])) continue;
                    const auto sh = v_shells.GetShell(group_d[g]);
                    if (!sh || *sh < 0 || *sh >= report_shell_count) continue;
                    blk_excess[b][*sh].push_back(group_excess[g]);
                }
            }, 512);
            std::vector<std::vector<double>> excess(report_shell_count);
            for (auto &be : blk_excess)
                for (int sh = 0; sh < report_shell_count; ++sh)
                    excess[sh].insert(excess[sh].end(), be[sh].begin(), be[sh].end());
            std::vector<double> v_anom(report_shell_count, 0.0);
            for (int sh = 0; sh < report_shell_count; ++sh) {
                auto &v = excess[sh];
                if (v.empty()) continue;
                const size_t mid = v.size() / 2;
                std::nth_element(v.begin(), v.begin() + mid, v.end());
                v_anom[sh] = std::max(0.0, v[mid]) / 4.0;
            }
            reject_var_add.assign(n_groups, 0.0f);
            ParallelChunks(n_groups, ThreadsForWork(n_groups, nthreads), [&](int glo, int ghi) {
                for (int g = glo; g < ghi; ++g) {
                    if (!std::isfinite(group_d[g])) continue;
                    const auto sh = v_shells.GetShell(group_d[g]);
                    if (sh && *sh >= 0 && *sh < report_shell_count)
                        reject_var_add[g] = static_cast<float>(v_anom[*sh]);
                }
            });
        }
    }

    // The CC1/2 half-sets, assigned once for the whole pass: which reflection an observation belongs to
    // and whether it is usable at all are fixed here, and neither depends on the error model that the
    // merge below refits. Rank parity within the reflection - see AssignHalvesOfMembers - so the halves are
    // balanced and identical on the host and device paths.
    sub("halves+factors");
    std::vector<uint64_t> &obs_key = merge_obs_key;
    std::vector<uint8_t> &merge_half = merge_half_set;
    obs_key.resize(fulls.size());
    merge_half.resize(fulls.size());
    bool did_gpu_halves = false;
#ifdef JFJOCH_USE_CUDA
    // On the device where the merge is: integer work, the same halves.
    if (use_gpu_merge) {
        gpu_->MergeHalves(obs_key.data(), merge_half.data());
        did_gpu_halves = true;
    }
#endif
    if (!did_gpu_halves) {
        ParallelChunks(static_cast<int>(fulls.size()), ThreadsForWork(fulls.size(), nthreads),
                       [&](int lo, int hi) {
            for (int i = lo; i < hi; ++i) {
                obs_key[i] = ObservationKey(fulls[i].h, fulls[i].k, fulls[i].l, fulls[i].frame);
                merge_half[i] = 0;
            }
        });
        // mf.group is already this array: it was filled with the same `usable_merge(o) ? o.group : -1`
        // above, on all threads, so a second serial walk over the fat records only rebuilds it.
        // A group's members are its stretch of the group CSR with the unusable fulls left out.
        ParallelBlocks(n_groups, nthreads, [&](int, int g0, int g1) {
            std::vector<int32_t> member;
            for (int g = g0; g < g1; ++g) {
                member.clear();
                for (int p = fulls_group_start[g]; p < fulls_group_start[g + 1]; ++p)
                    if (mf.group[fulls_group_perm[p]] == g) member.push_back(fulls_group_perm[p]);
                AssignHalvesOfMembers(obs_key, member.data(), static_cast<int>(member.size()), merge_half);
            }
        }, 512);
    }

    // ---- CC1/2 weight (MergedReflection::cc_weight): the precision each half-set WOULD have had with
    //      every observation at the run's typical frame scale, over the precision it has. An observation
    //      from a frame the crystal barely diffracted on was scaled up by G_ref/G, so it carries
    //      (G_ref/G)^2 more counting variance than the same observation at the typical scale; that
    //      factor, and nothing intensity-dependent, is what the pair is discounted by. G_ref =
    //      sum G^3 / sum G^2 over the usable observations: the precision-weighted typical scale, which
    //      the dead frames cannot drag down however many of them there are. A frame brighter than
    //      typical earns nothing (the factor is floored at 1), so on a sweep without a weak stretch
    //      every weight is 1 and the CC1/2 is the plain Pearson it was. G is the frame's scale taken
    //      before the correction surfaces (frame_scale_fulls), which are per-observation and
    //      resolution-dependent and are not a property of the frame. Internal, not reported: the weight
    //      enters the CC1/2 the processing decides on (cc_half_internal, the resolution cut); the
    //      reported CC1/2 is the plain Pearson of the half-set means. ----
    // Counts, so the blocks may add theirs up in any split.
    std::vector<int64_t> n_obs_frame(frame_scale_fulls.size(), 0);
    {
        const int nb = ReductionBlocks(n_full, 65536);
        std::vector<std::vector<int64_t>> blk(nb, std::vector<int64_t>(frame_scale_fulls.size(), 0));
        ParallelBlocks(n_full, nthreads, [&](int b, int lo, int hi) {
            for (int i = lo; i < hi; ++i)
                if (mf.group[i] >= 0) ++blk[b][fulls[i].frame];
        }, 65536);
        for (const auto &c : blk)
            for (size_t f = 0; f < c.size(); ++f) n_obs_frame[f] += c[f];
    }
    const std::vector<double> frame_cc_factor = CCHalfFrameFactors(frame_scale_fulls, n_obs_frame);

    // ---- Merge: per-group inverse-variance sums with corrected sigma + deterministic half sets, then
    //      export. In a lambda because the automatic resolution cutoff below re-runs it once the error
    //      model has been refitted on the reflections that survive the cut. ----
    FillVector<Accum> &acc = merge_acc;
    Result &result = core.result;
    std::vector<double> &merged_I = merge_merged_I;
    // Each group's ice-ring band factor (DecideIceRings): 1 off the rings, 0 for a band left out. Every
    // observation of the group enters the merge at this times its own weight, and so it does wherever the
    // fulls are taken again - the anomalous split and the export.
    std::vector<double> &ice_weight = core.ice_weight;
    size_t &reject_count = core.reject_count;
    std::vector<uint8_t> &rejected_obs = merge_rejected;   // per-full outlier-rejected flag (both paths)

    // ---- The Wilson test (WilsonOutliers.h): every observation against the intensity distribution of
    //      its shell, beside the median test. It reaches what the median cannot - a reflection measured
    //      once or twice, and an artefact that outweighs its mates and becomes the median - and its
    //      reflection is the group, or with the hands merged separately the Friedel pair, which is
    //      what the median pools too. On the written merges only: the
    //      search merges run in P1 and its subgroups, where an axial reflection has epsilon 1 and the
    //      rows the screw-axis test reads are the ones a wrong epsilon would call improbable. ----
    const bool wilson_test = core.wilson_test = reject_outliers && !for_search;
    std::vector<float> group_epsilon;
    std::vector<uint8_t> group_centric;
    if (wilson_test) {
        const gemmi::GroupOps gops = Group().operations();
        group_epsilon.resize(n_groups);
        group_centric.resize(n_groups);
        ParallelChunks(n_groups, ThreadsForWork(n_groups, nthreads), [&](int lo, int hi) {
            for (int g = lo; g < hi; ++g) {
                const gemmi::Op::Miller hkl{group_h[g], group_k[g], group_l[g]};
                group_epsilon[g] = static_cast<float>(std::max(1, gops.epsilon_factor_without_centering(hkl)));
                group_centric[g] = gops.is_reflection_centric(hkl) ? 1 : 0;
            }
        });
    }
    // Expected false rejections per dataset.
    constexpr double WILSON_ALPHA = 0.01;
    WilsonOutlierResult &wilson = core.wilson;
    std::vector<int32_t> &wilson_full = core.wilson_full;
    auto run_merge = [&]() {
        // The device path's unpack below writes every field of every group - MergeAccumKernel fills the
        // empty ones too - so there this only has to be the right size. The host path accumulates into
        // it with += and does need the zeroes.
        if (use_gpu_merge) acc.resize(n_groups);
        else acc.assign(n_groups, ACCUM_EMPTY);
        merged_I.resize(n_groups);
        ice_weight.assign(n_groups, 1.0);
        rejected_obs.resize(fulls.size());
        ParallelChunks(n_groups, ThreadsForWork(n_groups, nthreads), [&](int lo, int hi) {
            std::fill(merged_I.begin() + lo, merged_I.begin() + hi, NAN);
        });
        ParallelChunks(n_full, ThreadsForWork(fulls.size(), nthreads), [&](int lo, int hi) {
            std::fill(rejected_obs.begin() + lo, rejected_obs.begin() + hi, uint8_t{0});
        });
        reject_count = 0;
        if (wilson_test) {
            // Each observation with its OWN sigma, the error model evaluated at its own intensity: the
            // reflection's mean, which the merge weights use, is exactly what an artefact inflates.
            // Which fulls take part, in order, and then each one's record on its own - on all threads.
            wilson_full = KeptIndices(n_full, nthreads, [&](int i) { return mf.group[i] >= 0; });
            std::vector<WilsonObservation> &wobs = merge_wobs;
            wobs.resize(wilson_full.size());
            ParallelChunks(static_cast<int>(wobs.size()), ThreadsForWork(wobs.size(), nthreads),
                           [&](int lo, int hi) {
                for (int j = lo; j < hi; ++j) {
                    const int g = mf.group[wilson_full[j]];
                    const Obs &o = fulls[wilson_full[j]];
                    const float I_corr = o.I * o.corr;
                    wobs[j] = {I_corr, ModelSigma(o, I_corr, o.sigma * o.corr), o.d, group_epsilon[g],
                               group_centric[g] != 0, o.clipped != 0, merge_friedel ? g : pair_of_group[g],
                               HKLFriedelKey(o.h, o.k, o.l)};
                }
            });
            // On the device where the merge is: the same test to the bit (WilsonOutliersGPU.h).
            bool did_gpu_wilson = false;
#ifdef JFJOCH_USE_CUDA
            if (use_gpu_merge) {
                wilson = WilsonOutliersGPU(wobs, WILSON_ALPHA);
                did_gpu_wilson = true;
            }
#endif
            if (!did_gpu_wilson)
                wilson = WilsonOutliers(wobs, WILSON_ALPHA, nthreads);
            for (size_t j = 0; j < wobs.size(); ++j)
                if (wilson.rejected[j]) rejected_obs[wilson_full[j]] = 1;
        }
        // The multiplicative part of the outlier band (OutlierBand.h): the measured spread, or the error
        // model's b where nothing could be measured.
        const double mult_sd = std::isfinite(reject_log_sd) ? reject_log_sd : error_model_b;
        const double reject_up = std::expm1(reject_nsigma * mult_sd);
        const double reject_down = -std::expm1(-reject_nsigma * mult_sd);
        sub("mg accum");
        bool did_gpu_acc = false;
#ifdef JFJOCH_USE_CUDA
        if (use_gpu_merge) {
            gpu_->MergeAccum(error_model_a, error_model_b, error_model_active,
                             reject_outliers, reject_nsigma, mult_sd, reject_median.data(),
                             reject_var_add.empty() ? nullptr : reject_var_add.data(), merge_half.data(),
                             frame_cc_factor.data(), rejected_obs.data());
            // Downloaded a slice of groups at a time and unpacked straight into acc, so the host never
            // holds a second full-length copy of the accumulators - on a large cell that is most of a
            // gigabyte beside acc itself. Resized, not sized vectors: the download writes every element
            // (the kernel fills the empty groups too), and a member for the same reason as FullsStaging.
            // Per-group and independent, so the unpack splits; the rejected count is an integer sum and
            // does not care in which order the chunks add theirs in.
            constexpr int ACC_SLICE = 1 << 20;
            MergeAccumStaging &ms = merge_accum;
            ms.Resize(std::min(n_groups, ACC_SLICE));
            std::atomic<size_t> rejected_total{0};
            for (int g0 = 0; g0 < n_groups; g0 += ACC_SLICE) {
                const int cnt = std::min(ACC_SLICE, n_groups - g0);
                gpu_->MergeAccumRange(g0, cnt, ms.swI.data(), ms.sw.data(), ms.swIh0.data(), ms.swIh1.data(),
                                      ms.swh0.data(), ms.swh1.data(), ms.swh_typ0.data(), ms.swh_typ1.data(),
                                      ms.nh0.data(), ms.nh1.data(), ms.d.data(), ms.rej.data(),
                                      ms.on_ice.data());
                ParallelChunks(cnt, ThreadsForWork(cnt, nthreads), [&](int lo, int hi) {
                    size_t rej = 0;
                    for (int i = lo; i < hi; ++i) {
                        Accum &a = acc[g0 + i];
                        a.swI = ms.swI[i]; a.sw = ms.sw[i]; a.swIh[0] = ms.swIh0[i]; a.swIh[1] = ms.swIh1[i];
                        a.swh[0] = ms.swh0[i]; a.swh[1] = ms.swh1[i];
                        a.swh_typ[0] = ms.swh_typ0[i]; a.swh_typ[1] = ms.swh_typ1[i];
                        a.nh[0] = static_cast<size_t>(ms.nh0[i]); a.nh[1] = static_cast<size_t>(ms.nh1[i]);
                        a.d = static_cast<float>(ms.d[i]);
                        a.on_ice = ms.on_ice[i] != 0;
                        rej += static_cast<size_t>(ms.rej[i]);
                    }
                    rejected_total += rej;
                });
            }
            gpu_->MergeAccumRelease();
            reject_count = rejected_total;
            did_gpu_acc = true;
        }
#endif
        // The threads split the GROUPS, each walking a group's fulls over the group CSR, so every group
        // is still summed in index order; the rejection count is an integer sum, added up per block.
        if (!did_gpu_acc) {
            std::vector<size_t> blk_rejected(ReductionBlocks(n_groups, 512), 0);
            ParallelBlocks(n_groups, nthreads, [&](int blk, int g0, int g1) {
                for (int g = g0; g < g1; ++g) {
                    for (int p = fulls_group_start[g]; p < fulls_group_start[g + 1]; ++p) {
                        const int i = fulls_group_perm[p];
                        if (mf.group[i] != g) continue;   // usable_merge
                        const Obs &o = fulls[i];
                        if (rejected_obs[i]) {   // by the Wilson test above
                            ++blk_rejected[blk];
                            continue;
                        }
                        const float I_corr = o.I * o.corr;
                        float sigma_corr = o.sigma * o.corr;
                        sigma_corr = CorrectedSigma(o, I_corr, sigma_corr);
                        if (reject_outliers && error_model_active && std::isfinite(reject_median[o.group])) {
                            // The pooled pair, widened by the shell's measured anomalous variance.
                            const double v_add = reject_var_add.empty() ? 0.0 : reject_var_add[o.group];
                            const double I_b = std::isfinite(em_mean[o.group]) ? em_mean[o.group] : I_corr;
                            if (OutsideOutlierBand(I_corr, reject_median[o.group], reject_nsigma,
                                                   static_cast<double>(sigma_corr) * sigma_corr + v_add, I_b,
                                                   ModelB(o) * I_b, reject_up, reject_down)) {
                                ++blk_rejected[blk];
                                rejected_obs[i] = 1;
                                continue;
                            }
                        }
                        const double w = 1.0 / (static_cast<double>(sigma_corr) * sigma_corr);
                        const double wI = w * I_corr;
                        auto &a = acc[o.group];
                        const int half = merge_half[i];
                        a.swI += wI; a.sw += w;
                        a.swIh[half] += wI; a.swh[half] += w; a.nh[half]++;
                        a.swh_typ[half] += w * frame_cc_factor[o.frame];
                        // Any contributing observation on an ice ring marks the merged reflection (as
                        // MergeOnTheFly does on the stills path): the ice-ring bands decision below reads it,
                        // and so does the CC1/2 resolution-cutoff fit, which must not read ring signal as
                        // crystal signal.
                        if (o.unscaled & UNSCALED_ICE) a.on_ice = true;
                        if (!std::isfinite(a.d) && std::isfinite(o.d) && o.d > 0.0f) a.d = o.d;
                    }
                }
            }, 512);
            for (size_t r : blk_rejected) reject_count += r;
        }
        sub("mg d+export");
        // A merged reflection's d from the cell the completeness denominator is enumerated with, not
        // from whichever frame first observed it: a per-frame cell puts a reflection near a shell edge
        // on the other side of it from its possible twin, and a shell then reads above 100 %.
        if (reference_cell) {
            const CrystalLattice latt(*reference_cell);
            ParallelChunks(n_groups, ThreadsForWork(n_groups, nthreads), [&](int glo, int ghi) {
                for (int g = glo; g < ghi; ++g) {
                    if (!std::isfinite(acc[g].d)) continue;
                    const double q = (group_h[g] * latt.Astar() + group_k[g] * latt.Bstar()
                                      + group_l[g] * latt.Cstar()).Length();
                    if (q > 1e-6) acc[g].d = static_cast<float>(1.0 / q);
                }
            });
        }
        // ---- The ice-ring bands: merged as they are, down-weighted or left out, ring by ring
        //      (DecideIceRings). Applied to the accumulators, so the export, the statistics and the
        //      half-set CC all see the same reflections. Not on a search merge, which leaves the ice
        //      out already. ----
        if (!for_search) {
            std::vector<int32_t> ice_g;
            std::vector<MergedReflection> ice_in;
            for (int g = 0; g < n_groups; ++g) {
                const auto &a = acc[g];
                if (!(a.sw > 0.0) || !std::isfinite(a.d) || !(a.d > 0.0f)) continue;
                MergedReflection m{};
                m.I = static_cast<float>(a.swI / a.sw);
                m.sigma = static_cast<float>(1.0 / std::sqrt(a.sw));
                m.d = a.d;
                m.on_ice_ring = a.on_ice;
                ice_g.push_back(g);
                ice_in.push_back(m);
            }
            const bool any_ice = std::any_of(ice_in.begin(), ice_in.end(),
                                             [](const MergedReflection &m) { return m.on_ice_ring; });
            if (any_ice) {
                const IceRingDecision ice = DecideIceRings(ice_in);
                for (size_t j = 0; j < ice_g.size(); ++j) {
                    const double f = ice.weight_factor[j];
                    if (f == 1.0) continue;
                    ice_weight[ice_g[j]] = f;
                    auto &a = acc[ice_g[j]];
                    a.swI *= f; a.sw *= f;
                    for (int i = 0; i < 2; ++i) { a.swIh[i] *= f; a.swh[i] *= f; a.swh_typ[i] *= f; }
                    if (f == 0.0) a.nh[0] = a.nh[1] = 0;
                }
                for (const auto &z : ice.zones)
                    logger->Info("Ice ring {:.3f} A {}: {} reflections against {} off the ring, bias {:+.1f} sigma, "
                                 "variance x{:.2f} ({:+.1f} sigma) - {}", z.ring_d,
                                 IceRingZoneName(z.zone), z.n,
                                 z.n_neighbours, z.bias_z, z.var_ratio, z.var_ratio_z, IceRingActionName(z.action));
                result.ice_ring_verdicts = ice.zones;
            }
        }
        // ---- Export merged reflections. ----
        // Which groups are written, in group order, then each one's record on its own - on all threads.
        // A group is written when it has weight and a resolution.
        const std::vector<int32_t> written = KeptIndices(n_groups, nthreads, [&](int g) {
            return !(acc[g].sw <= 0.0) && std::isfinite(acc[g].d) && acc[g].d > 0.0f;
        });
        result.merged.resize(written.size());
        ParallelChunks(static_cast<int>(written.size()), ThreadsForWork(written.size(), nthreads), [&](int lo, int hi) {
            for (int j = lo; j < hi; ++j) {
                const int g = written[j];
                const auto &a = acc[g];
                MergedReflection mr{};
                mr.h = group_h[g]; mr.k = group_k[g]; mr.l = group_l[g];
                mr.I = static_cast<float>(a.swI / a.sw);
                // Plain inverse-variance merged sigma. The error model's systematic term (b*I)^2 is measured
                // from the scatter BETWEEN a reflection's symmetry equivalents, i.e. from exactly the part of
                // the error that is NOT common to them, so it averages down over the multiplicity like the
                // counting part and the merge must not hold it back. XDS behaves the same way: its merged
                // I/sigma runs far above its own reported ISa in the strong low-resolution shells.
                mr.sigma = static_cast<float>(1.0 / std::sqrt(a.sw));
                mr.I_half[0] = mr.I_half[1] = NAN;
                mr.sigma_half[0] = mr.sigma_half[1] = NAN;
                mr.d = a.d;
                mr.on_ice_ring = a.on_ice;
                mr.n_obs = static_cast<int32_t>(a.nh[0] + a.nh[1]);
                if (a.nh[0] + a.nh[1] > 0 && a.swh[0] > 0.0 && a.swh[1] > 0.0) {
                    for (int i = 0; i < 2; ++i) {
                        mr.I_half[i] = static_cast<float>(a.swIh[i] / a.swh[i]);
                        mr.sigma_half[i] = static_cast<float>(1.0 / std::sqrt(a.swh[i]));
                    }
                    mr.cc_weight = static_cast<float>((1.0 / a.swh_typ[0] + 1.0 / a.swh_typ[1])
                                                      / (1.0 / a.swh[0] + 1.0 / a.swh[1]));
                }
                merged_I[g] = mr.I;
                result.merged[j] = mr;
            }
        });
    };
    sub("merge 1");
    run_merge();
    sub("cutoff+refit+merge 2");

    // Automatic high-resolution cutoff (post-merge): trim the written reflections + reported shells to
    // the CC1/2 fall-off. The scaling and combine above ran over the full range, and the per-image
    // _process.h5 is written elsewhere from the partials, so no data is lost. A manual
    // --scaling-high-resolution (d_min_limit) wins; the P1 search merge (for_search) is never cut, so
    // the space-group search still sees the full range.
    // Diagnostic only: the same fit on the plain CC1/2, before the cut trims the reflections. It is
    // reported beside the applied cut and decides nothing.
    if (!d_min_limit && !for_search && resolution_cutoff_method == ResolutionCutoffMethod::CCHalfLogistic) {
        const auto plain = ComputeCCHalfLogisticCutoff(result.merged, resolution_cc_target, *logger,
                                                       /*weighted=*/false);
        result.resolution_fit_plain_A = plain.d_fit;
        result.resolution_cut_plain_A = plain.d_cut;
        logger->Info("Resolution fit on the plain CC1/2 (diagnostic, not applied): crossing {}, cut {}",
                     plain.d_fit ? fmt::format("{:.2f} A", *plain.d_fit) : "none",
                     plain.d_cut ? fmt::format("{:.2f} A", *plain.d_cut) : "none");
    }
    const std::optional<double> effective_d_min = core.effective_d_min = ApplyResolutionCutoff(
        result.merged, d_min_limit, resolution_cutoff_method, resolution_cc_target, for_search, *logger,
        &result.resolution_fit_A);

    // The error model has to be calibrated on the reflections that are kept, not on the ones that are
    // thrown away: on a default run the cut can remove the majority of the measured range, and a fit
    // spanning it is dominated by reflections that are not written (measured on one run: a = 0.28,
    // b = 0.159 over the full range against a = 0.42, b = 0.119 over the kept one, on 40% of the
    // observations the whole-range fit saw). A manual limit needs nothing here - it already
    // restricted the observations at ingest - so this is the automatic cut catching up with it.
    // The circularity is resolved by direction: the cutoff is read from the provisional merge, and
    // CC1/2 is a correlation of the two half-set MEANS, which the sigma scale barely moves; the sigmas
    // are then calibrated on the population the cutoff chose. One refinement, not an iteration.
    if (effective_d_min && effective_d_min != d_min_limit) {
        std::vector<Sample> &in_range = em_cut_pool;
        in_range.clear();
        in_range.reserve(samples.size());
        std::vector<int32_t> in_range_segment;
        for (size_t j = 0; j < samples.size(); ++j)
            if (samples[j].d >= *effective_d_min) {
                in_range.push_back(samples[j]);
                if (!segments.empty()) in_range_segment.push_back(sample_segment[j]);
            }
        FitMergeErrorModel(in_range);
        if (!segments.empty() && error_model_active)
            fit_segment_models(in_range, in_range_segment);
        run_merge();
        std::erase_if(result.merged, [&](const MergedReflection &m) {
            return std::isfinite(m.d) && m.d < *effective_d_min;
        });
    }
}

RotationScaleMerge::Result RotationScaleMerge::MergeOutputs(int n_groups, bool full_stats) {
    // What the core left (MergeCore): the error model, the outlier verdicts and the merged reflections.
    MergeCoreState &core = merge_core;
    const bool for_search = core.for_search;
    const bool use_gpu_merge = core.use_gpu_merge;
    const int n_full = static_cast<int>(fulls.size());
    auto usable_merge = [&](const Obs &o) {
        return UsableFull(o) && !(for_search && o.unscaled);
    };
    const MergeFields &mf = merge_fields;
    const std::vector<double> &em_mean = core.em_mean;
    const double &error_model_a = core.error_model_a, &error_model_b = core.error_model_b;
    bool &error_model_active = core.error_model_active;
    const std::vector<Sample> *chi2_pool = core.chi2_pool;
    const double chi2_a = core.chi2_a, chi2_b2 = core.chi2_b2;
    const bool error_model_b_unmeasured = core.error_model_b_unmeasured;
    const bool &error_model_b_resolved = core.error_model_b_resolved;
    const bool error_model_a_at_bound = core.error_model_a_at_bound;
    const std::vector<Sample> &samples = em_samples;
    const std::vector<uint64_t> &obs_key = merge_obs_key;
    const FillVector<Accum> &acc = merge_acc;
    const std::vector<double> &merged_I = merge_merged_I;
    const std::vector<double> &ice_weight = core.ice_weight;
    const size_t reject_count = core.reject_count;
    const std::vector<uint8_t> &rejected_obs = merge_rejected;
    const bool wilson_test = core.wilson_test;
    const WilsonOutlierResult &wilson = core.wilson;
    const std::vector<int32_t> &wilson_full = core.wilson_full;
    const std::optional<double> effective_d_min = core.effective_d_min;
    // A kept core stays whole for the final merge (MergeCoreReusable), so its result is copied out.
    Result result = core.kept ? core.result : std::move(core.result);

    std::unique_ptr<TimingMark> sub_mark;
    auto sub = [&](const char *n) { sub_mark.reset(); sub_mark = std::make_unique<TimingMark>(*logger, std::string("rsm/m ") + n); };
    sub("export");

    // The same fulls unmerged, for the SHELX file: those the final merge above accumulated - usable,
    // not rejected by either outlier test, inside the cut (judged on the group's d, as the merged
    // reflections are) - each with the sigma the merge weighted it by, an ice-ring band's factor included.
    if (export_scaled_fulls && full_stats && !for_search) {
        // Which fulls, in order, and then each one's record on its own - on all threads.
        // The fulls of one sweep of several (uncut) also hand back the reflections the group extinguishes:
        // a joint merge searches its own space group, and the screw axes are decided on exactly these.
        const gemmi::GroupOps ops = Group().operations();
        auto extinguished = [&](const Obs &o) {
            return export_scaled_fulls_uncut && o.group < 0 && frame_cell_ok[o.frame] && o.corr > 0.0f
                   && std::isfinite(o.corr) && std::isfinite(o.I) && o.d > 0.0f
                   && ops.is_systematically_absent({{o.h, o.k, o.l}});
        };
        const std::vector<int32_t> kept = KeptIndices(n_full, nthreads, [&](int i) {
            const int g = mf.group[i];
            if (g < 0)
                return extinguished(fulls[i]);
            return !rejected_obs[i] && std::isfinite(merged_I[g])
                   && (export_scaled_fulls_uncut || !(effective_d_min && acc[g].d < *effective_d_min));
        });
        result.scaled_fulls.resize(kept.size());
        const DiffractionGeometry export_geom = x.GetDiffractionGeometry();
        ParallelChunks(static_cast<int>(kept.size()), ThreadsForWork(kept.size(), nthreads), [&](int lo, int hi) {
            for (int j = lo; j < hi; ++j) {
                const Obs &o = fulls[kept[j]];
                const float I_corr = o.I * o.corr;
                const float sigma = o.group >= 0 ? static_cast<float>(CorrectedSigma(o, I_corr, o.sigma * o.corr)
                                                                      / std::sqrt(ice_weight[o.group]))
                                                 : ModelSigma(o, I_corr, o.sigma * o.corr);
                result.scaled_fulls[j] = {o.h, o.k, o.l, I_corr, sigma,
                                          o.image_number, o.corr * o.corr * o.var_bkg, o.corr * o.var_per_I,
                                          o.capture, o.d};
                // The diffracted beam in the crystal, from the frame's own lattice (a single sweep only:
                // a joint merge's fulls carry theirs from their own sweep, ScaledFull::s1_cell).
                if (segments.empty() && std::isfinite(o.px) && std::isfinite(o.py)) {
                    const CrystalLattice &l = partials_out[o.frame].latt;
                    if (l.CalcVolume() > 0.0f) {
                        const Coord s1 = export_geom.LabCoord(o.px, o.py).Normalize();
                        result.scaled_fulls[j].s1_cell[0] = l.Vec0() * s1;
                        result.scaled_fulls[j].s1_cell[1] = l.Vec1() * s1;
                        result.scaled_fulls[j].s1_cell[2] = l.Vec2() * s1;
                    }
                }
            }
        });
    }

    // What the stretch hypothesis (Run) judges this merge on: the same fulls the export above takes, each with
    // the sigma the merge weighted it by, the ones outside the stretches held out.
    held_out_obs = {};
    const auto &held_out_stretches = stretch_hypothesis.empty() ? flagged_stretches : stretch_hypothesis;
    if (held_out_open && full_stats && !for_search && !held_out_stretches.empty()) {
        std::vector<uint8_t> in_stretch(n_frames, 0);
        for (const auto &[f0, f1] : held_out_stretches)
            std::fill(in_stretch.begin() + f0, in_stretch.begin() + f1 + 1, 1);
        const HKLKeyGenerator keygen(/*merge_friedel=*/true, Group());
        for (int i = 0; i < n_full; ++i) {
            const int g = mf.group[i];
            if (g < 0 || !std::isfinite(merged_I[g]) || (effective_d_min && acc[g].d < *effective_d_min))
                continue;
            const Obs &o = fulls[i];
            const float I_corr = o.I * o.corr;
            held_out_obs.push_back({keygen(o.h, o.k, o.l).pack(), I_corr, CorrectedSigma(o, I_corr, o.sigma * o.corr),
                                    o.d, !in_stretch[o.frame], static_cast<bool>(rejected_obs[i]), o.frame, o.h, o.k,
                                    o.l});
        }
    }

    // Asymptotic I/sigma. ISa is by definition the I -> infinity limit of the signal-to-noise, i.e. the
    // reproducibility of the strongest reflections (Diederichs (2010) Acta Cryst. D66, 733-740). The
    // (a, b) fit above spans the whole intensity range, and a mild excess of scatter at intermediate
    // intensity raises its systematic term `b`, so 1/b understates that limit. Read it instead directly
    // from the strong equivalents: for each well-measured reflection group the counting-subtracted
    // fractional scatter of its symmetry mates estimates the systematic term, and the robust median over
    // strong groups is the asymptote. Report-only: it is the reported ISa, nothing downstream uses it.
    // Host-side over the merged fulls, so CPU and GPU agree. Taken once, on the error model as it
    // finally stands: nothing between the fits reads it, so an estimate made before the resolution
    // cutoff's refit is only overwritten, and it costs a pass over every full scattered into a
    // per-group array as long as the group count.
    // Not measured on a merge whose numbers nothing reads (the geometry pre-pass, the discarded
    // pre-correction CC1/2 merge): it is a report-only diagnostic, and the group-scatter array alone is
    // a few hundred megabytes value-initialised on one thread at a million groups.
    sub("asymptote+chi2+rfree");
    double error_model_b_asymptotic = error_model_b;
    if (full_stats && error_model_active) {
        FillVector<GroupScatter> &gs = asymptote_scatter;
        gs.resize(n_groups);
        bool did_gpu_scatter = false;
#ifdef JFJOCH_USE_CUDA
        // On the device where the merge is, to the same bits.
        if (use_gpu_merge) {
            FillVector<double> sum(n_groups), sum_sq(n_groups), sum_var(n_groups);
            FillVector<int32_t> n(n_groups);
            gpu_->MergeGroupScatter(sum.data(), sum_sq.data(), sum_var.data(), n.data());
            ParallelChunks(n_groups, ThreadsForWork(n_groups, nthreads), [&](int lo, int hi) {
                for (int g = lo; g < hi; ++g) gs[g] = {sum[g], sum_sq[g], sum_var[g], n[g]};
            });
            did_gpu_scatter = true;
        }
#endif
        // Split by groups, as the Bijvoet sums above: every group is still summed in index order.
        if (!did_gpu_scatter) {
            ParallelBlocks(n_groups, nthreads, [&](int, int g0, int g1) {
                for (int gi = g0; gi < g1; ++gi) {
                    gs[gi] = {0.0, 0.0, 0.0, 0};
                    for (int p = fulls_group_start[gi]; p < fulls_group_start[gi + 1]; ++p) {
                        const int i = fulls_group_perm[p];
                        if (mf.group[i] != gi) continue;
                        const double I_corr = static_cast<double>(mf.I[i]) * mf.corr[i];
                        const double sigma_corr = static_cast<double>(mf.sigma[i]) * mf.corr[i];
                        auto &g = gs[gi];
                        g.sum += I_corr; g.sum_sq += I_corr * I_corr;
                        g.sum_var += CountingVariance(fulls[i], em_mean[gi], sigma_corr * sigma_corr);
                        ++g.n;
                    }
                }
            }, 512);
        }
        // Per-group counting-subtracted fractional systematic variance, paired with the group's I/sigma.
        // Two conventions decide whether this measures anything:
        //  * the counting term is the error model's OWN, a*sigma^2. Subtracting the raw sigma^2 while the
        //    fit has just concluded the counting variance is a*sigma^2 leaves a bias of (1-a)*sigma^2,
        //    which at the I/sigma admitted here is the same size as the systematic being measured - so at
        //    a < 1 the per-group value collapses onto zero and 1/b_asy reports an impossible I/sigma.
        //    The I/sigma that selects "strong" uses the same counting term, so the gate and the
        //    subtraction agree about what a strong reflection is.
        //  * the sample variance of n observations is chi^2_(n-1)-distributed, and its MEDIAN lies below
        //    its mean (16% at n = 5, 5% at n = 13). Taking a median across groups of a variance minus an
        //    unbiased counting term therefore subtracts more than it should, again by an amount
        //    comparable to the systematic. Rescale each group's variance to be median-unbiased first
        //    (Wilson-Hilferty median(chi^2_k) = k*(1-2/9k)^3, exact to 0.4% for k >= 4) - the same
        //    median-to-mean conversion the (a, b) fit does with CHI2_1_MEDIAN.
        // The clamp at zero is gone with them: median(max(x,0)) = max(median(x),0), so it never moved a
        // positive median, and a negative median is the informative answer "not measurable here".
        sub("asy groups");
        std::vector<std::pair<double, double>> group_scatter;   // (systematic b^2, I/sigma)
        for (const auto &g : gs) {
            if (g.n < 5) continue;
            const double mean = g.sum / g.n;
            const double counting = error_model_a * (g.sum_var / g.n);
            if (mean <= 0.0 || counting <= 0.0) continue;
            const double k = g.n - 1;
            const double median_of_chi2 = std::pow(1.0 - 2.0 / (9.0 * k), 3);
            const double variance = (g.sum_sq - g.sum * g.sum / g.n) / k / median_of_chi2;
            group_scatter.push_back({(variance - counting) / (mean * mean),
                                     mean / std::sqrt(counting)});
        }
        // The threshold is relaxed on weak / radiation-damaged data that has too few strong reflections
        // for the tight one. A tier that HAS enough groups gives its answer and is not retried lower
        // because that answer came out small - the retry is what made the report flip between 1/b and an
        // absurd value on consecutive merges of statistically identical data.
        auto asymptote_above = [&](double snr_min, size_t min_groups) -> std::optional<double> {
            std::vector<double> b2;
            for (const auto &[b2_value, snr] : group_scatter)
                if (snr >= snr_min) b2.push_back(b2_value);
            return b2.size() >= min_groups ? std::optional(median_of(b2)) : std::nullopt;
        };
        auto b2_asy = asymptote_above(20.0, 100);            // tight threshold on data that supports it
        if (!b2_asy) b2_asy = asymptote_above(10.0, 50);     // relaxed for weak / damaged data
        // A non-positive median means the strong equivalents reproduce each other to within counting
        // statistics: the asymptote is below what this data can resolve, so report the whole-range b
        // rather than an extreme extrapolated from noise. The asymptote can also only ever REFINE 1/b
        // upwards - that is the whole reason it is measured - so a strong-group estimate that comes out
        // WORSE than the fit's own b has not measured an asymptote at all: it means "strong" was
        // selected on a sigma scale that the fit itself rejects, which is what happens on data too weak
        // to have strong reflections. Inert on healthy data (b_asy sits 0-40% below b there).
        if (b2_asy && *b2_asy > 0.0)
            error_model_b_asymptotic = std::min(std::sqrt(*b2_asy), error_model_b);
    }

    // Guard a degenerate low-multiplicity fit: with too few symmetry equivalents both the (a, b) fit and
    // the per-group scatter collapse toward zero, and 1/b then reports an impossibly high asymptotic
    // I/sigma. Real macromolecular data does not exceed ISa ~50; past a generous cap report the asymptote
    // as unmeasured rather than emit a spurious extreme.
    constexpr double MIN_ASYMPTOTIC_B = 0.01;   // ISa cap 100
    result.isa_asymptotic = error_model_b_asymptotic >= MIN_ASYMPTOTIC_B ? 1.0 / error_model_b_asymptotic : 0.0;
    {
        const auto em = ToXdsErrorModel(error_model_a, error_model_b);
        result.isa = em.isa;
        result.isa_resolved = error_model_b_resolved;
        result.error_model_a = em.a;
        result.error_model_b = em.b;
    }
    // What the report prints of ISa: the interval of b^2 by a bootstrap over the reflections of the
    // pool the reported fit was handed. The two-SE test above reads its error off how far the 16 bins
    // miss the two-term line, which does not shrink with more data, so on a full sweep it can refuse a
    // b that every resampling of the reflections reproduces. The report prints it, and the choice of
    // the per-frame scale (ErrorModelResolved) reads it; only where there is a fit to resample: b
    // measured, a off its clamp, the final statistics.
    // Nothing in the rest of the merge reads the interval, so it is computed beside it and taken at its end.
    sub("isa bootstrap");
    std::future<std::optional<ErrorModelB2Interval>> isa_bootstrap;
    if (full_stats && error_model_active && chi2_pool && !error_model_b_unmeasured && !error_model_a_at_bound) {
        // 50 replicates of at most 100k samples each, one per thread: 0.2-0.5 s a merge on 8 threads.
        constexpr int ISA_BOOTSTRAP_REPLICATES = 50;
        constexpr size_t ISA_BOOTSTRAP_SAMPLES = 100000;
        isa_bootstrap = std::async(std::launch::async, [pool = chi2_pool, b2 = chi2_b2, nthreads = nthreads] {
            return BootstrapErrorModelB2(*pool, b2, ISA_BOOTSTRAP_REPLICATES, ISA_BOOTSTRAP_SAMPLES, nthreads);
        });
    }
    // Report-only, and only the LAST successful fit's chi2 is ever printed - so its median is taken
    // here, once, instead of in every fit: the pool is one sample per full and the median is a pass over
    // it plus an nth_element, ten times a run.
    double error_model_chi2 = 0.0;
    sub("chi2+rfree");
    if (full_stats && chi2_pool) {
        std::vector<double> &chi2 = em_chi2;
        chi2.clear();
        chi2.reserve(chi2_pool->size());
        for (const auto &s : *chi2_pool) {
            const double v = chi2_a * s.s2 + chi2_b2 * s.I2;
            if (v > 0.0) chi2.push_back(s.dev2 / v);
        }
        error_model_chi2 = chi2.empty() ? 0.0 : median_of(chi2) / CHI2_1_MEDIAN;
    }
    if (error_model_active) {
        // Reported in XDS's convention so the numbers can be read against a CORRECT.LP directly.
        // Two ISa are printed and they are different quantities: the whole-range 1/sqrt(a*b), which
        // is what XDS's ISa means, and the strong-reflection asymptote above, which XDS has no
        // equivalent of and which can only ever be the more optimistic of the two.
        const auto em = ToXdsErrorModel(error_model_a, error_model_b);
        if (error_model_b_unmeasured)
            logger->Warning("Error model (XDS convention): a={:.3f}, b NOT MEASURABLE - fewer than one "
                           "intensity bin's worth of reflections are strong enough to constrain it, so "
                           "b is held at 0 and ISa is not reported. chi2={:.2f}. This says the data do "
                           "not reach far enough for a systematic error to be seen, not that there is "
                           "none; a resolution range matched to the signal would measure it",
                           em.a, error_model_chi2);
        else if (!error_model_b_resolved)
            logger->Info("Error model (XDS convention): a={:.3f} b={:.3e} - b is not resolved from zero "
                        "(under two standard errors of the bin fit), 1/b = {:.1f}",
                        em.a, em.b, em.isa);
        else if (!full_stats)
            // Neither the asymptote nor the chi2 median was measured on this merge, so neither is
            // reported for it.
            logger->Info("Error model (XDS convention): a={:.3f} b={:.3e} ISa={:.1f}", em.a, em.b, em.isa);
        else if (result.isa_asymptotic > 0.0)
            logger->Info("Error model (XDS convention): a={:.3f} b={:.3e} ISa={:.1f} "
                        "(strong-reflection asymptote {:.1f}) chi2={:.2f}",
                        em.a, em.b, em.isa, result.isa_asymptotic, error_model_chi2);
        else
            logger->Info("Error model (XDS convention): a={:.3f} b={:.3e} ISa={:.1f} "
                        "(strong-reflection asymptote not measured) chi2={:.2f}",
                        em.a, em.b, em.isa, error_model_chi2);
    }

    // R-free flags and French-Wilson amplitudes are fields of the WRITTEN reflection, so a merge that
    // is not written needs neither. A search merge is never written either - the merge the run writes
    // is always made again in the group the search chose - so it takes no free set (on a P1 merge of a
    // high-symmetry lattice that is a serial walk of the lattice's holohedry over every reflection).
    // French-Wilson is deferred until after the anomalous accumulator below has attached I(+)/I(-), so
    // the two hands get their amplitudes in one pass.
    if (full_stats && !for_search)
        AssignRfreeFlags(result.merged, Group(), rfree_fraction, 500, reference_cell, nthreads);

    if (reject_count > 0)
        logger->Info("Merge outlier rejection: dropped {} observations", reject_count);
    if (wilson_test && wilson.n_tested > 0)
        logger->Info("Wilson outlier test: {} observations tested, "
                    "tail scale {:.2f}, bound E^2 > {:.1f} (acentric), {} rejected", wilson.n_tested,
                    wilson.tail_scale, wilson.bound, wilson.n_rejected);
    // ---- Statistics (report_shell_count shells): completeness, multiplicity, <I/sigma>, R_meas, CC1/2,
    //      SigAno and CCanom, over a shell grid. A lambda because the same merged reflections are
    //      binned a second time, over the reference range, when --report-resolution asked for that
    //      table (see the end of this function). The grid runs from grid_d_min (exclusive) to
    //      grid_d_max, and the completeness denominator is enumerated over exactly that. The fulls
    //      hold every group that was ingested, cut or not, so a grid reaching past the cut needs
    //      d_floor - the cut, as the erase above applied it, by group d - to keep the observations
    //      of the groups the run did not keep out of every count. The run's own grid needs it too:
    //      it bottoms 0.1% below the finest kept reflection, and the groups in that band were erased
    //      from the merge, so without the floor they would count in N_obs and R_meas but not in
    //      N_uniq. ----
    sub("statistics");
    const int n_shells = report_shell_count;
    struct AnomExport { float Ip = NAN, sIp = NAN, Im = NAN, sIm = NAN, half[2] = {NAN, NAN}; int32_t np = 0, nm = 0; };
    std::unordered_map<uint64_t, AnomExport> anom_export;   // filled by the run's own table only
    auto statistics_over = [&](const std::vector<MergedReflection> &merged, float grid_d_min,
                               float grid_d_max, float d_max_label, double d_floor,
                               bool own_table) -> MergeStatistics {
        ResolutionShells shells(grid_d_min, grid_d_max, n_shells);
        const auto shell_mean_1_d2 = shells.GetShellMeanOneOverResSq();
        const auto shell_min_res = shells.GetShellMinRes();

        struct ShellAcc {
            int unique = 0, total_obs = 0, possible = 0;
            double sum_i_over_sigma = 0.0; int n_i_over_sigma = 0;
            CorrelationCoefficient cc_half;            // plain Pearson: the reported CC1/2
            CorrelationCoefficient cc_half_internal;   // cc_weight-weighted: internal decisions, not reported
        };
        std::vector<ShellAcc> sa(n_shells);
        std::vector<int> possible(n_shells, 0);
        // Completeness is a reported quantity: it is read off the merge a pass writes out, never off the
        // ones the space-group search runs on the way there. Those are also the expensive ones to count -
        // the search merges in P1, where the list of possible reflections is the whole hemisphere rather
        // than an asymmetric unit of it - so enumerating it there is the largest single piece of work in
        // the merge that nothing goes on to read.
        if (reference_cell && !for_search)
            PossiblePerShell(Group(), *reference_cell, grid_d_min, grid_d_max,
                             shells, merge_friedel, possible, nthreads);
        for (int s = 0; s < n_shells; ++s) sa[s].possible = possible[s];

        sub("st merged walk");
        CorrelationCoefficient cc_half_overall, cc_half_internal_overall;
        for (const auto &m : merged) {
            const auto shell = shells.GetShell(m.d);
            if (!shell || *shell < 0 || *shell >= n_shells) continue;
            if (std::isfinite(m.I) && std::isfinite(m.sigma) && m.sigma > 0.0) {
                auto &s = sa[*shell];
                s.unique++;
                s.sum_i_over_sigma += m.I / m.sigma; s.n_i_over_sigma++;
                if (std::isfinite(m.I_half[0]) && std::isfinite(m.I_half[1])) {
                    s.cc_half.Add(m.I_half[0], m.I_half[1]);
                    cc_half_overall.Add(m.I_half[0], m.I_half[1]);
                    s.cc_half_internal.Add(m.I_half[0], m.I_half[1], m.cc_weight);
                    cc_half_internal_overall.Add(m.I_half[0], m.I_half[1], m.cc_weight);
                }
            }
        }

        sub("st rmeas");
        std::vector<double> rmeas_num(n_shells, 0.0), rmeas_den(n_shells, 0.0);
        double rmeas_num_all = 0.0, rmeas_den_all = 0.0;
        std::vector<double> urmeas_num(n_shells, 0.0), urmeas_den(n_shells, 0.0);
        double urmeas_num_all = 0.0, urmeas_den_all = 0.0;
        std::vector<double> rmerge_num(n_shells, 0.0), rpim_num(n_shells, 0.0);
        double rmerge_num_all = 0.0, rpim_num_all = 0.0;
        // R_meas and the observation counts behind the reported multiplicity. Report-only, and the last
        // full pass over the observations there is - so, like the correction surfaces, it is not made on a
        // merge whose numbers nobody reads, a search merge among them.
        if (full_stats && !for_search) {
            // R_meas: re-walk the fulls (Mask = cell only; no ice), accumulate |I_i - <I>| per
            // reflection - each observation weighted as the merge weights it, v = 1/sigma^2 under the
            // error model (corrected_sigma). The merge carries an observation from a frame the crystal
            // barely diffracted on at the small weight its scaled-up counting error gives it; counted at
            // full weight in R_meas, that frame's noise set the number while adding next to nothing to
            // the intensities it describes. Where the error model's proportional term dominates - the
            // strong reflections - the merge weights every frame alike, and so does this. Measured: a
            // sweep keeping 115 weak frames (scale 0.1-0.2 of the run's) read the same CC1/2, <I/sigma>
            // and CC to the model as the same sweep with 84 frames rejected, and R_meas 1.3-1.5x higher
            // in every shell. Per reflection the weights are normalised to Kish's effective count
            // n_eff = (sum v)^2 / sum v^2, which is n where the sigmas are equal, and there this is the
            // ordinary R_meas = sum sqrt(n/(n-1)) sum|I_i - <I>| / sum I_i.
            // The unweighted sums beside them give the ordinary r_meas; the weighted ones r_meas_weighted.
            FillVector<RmeasObs> &rmeas = merge_rmeas;
            rmeas.resize(n_groups);
            ParallelChunks(n_groups, ThreadsForWork(n_groups, nthreads), [&](int lo, int hi) {
                std::fill(rmeas.begin() + lo, rmeas.begin() + hi, RMEAS_EMPTY);
            });
            bool did_gpu_rmeas = false;
#ifdef JFJOCH_USE_CUDA
            if (use_gpu_merge) {
                // Per-group R_meas + usable count on the GPU; the shell is assigned per group (its fulls share d).
                RmeasStaging &rs = merge_rmeas_staging;
                rs.Resize(n_groups);
                gpu_->MergeRmeas(merged_I.data(), rs.absdev.data(), rs.sumI.data(), rs.wabsdev.data(), rs.wsumI.data(),
                                 rs.sumv.data(), rs.sumv2.data(), rs.n.data(), rs.nusable.data());
                // Each group on its own, on all threads; the observation counts are integers, so the blocks
                // may add theirs up in any split.
                const int nb = ReductionBlocks(n_groups, 4096);
                std::vector<std::vector<int>> blk_obs(nb, std::vector<int>(n_shells, 0));
                ParallelBlocks(n_groups, nthreads, [&](int blk, int g0, int g1) {
                    for (int g = g0; g < g1; ++g) {
                        if (rs.nusable[g] == 0 || acc[g].d < d_floor) continue;
                        const auto shell = shells.GetShell(acc[g].d);
                        if (!shell || *shell < 0 || *shell >= n_shells) continue;
                        // Count the MERGED population, not the R_meas one. The R_meas re-walk deliberately
                        // ignores the ice flag on a search pass, so its count includes observations that never
                        // entered `unique` - which inflates the reported multiplicity of whatever shell they
                        // land in. acc[g].nh is what actually went into this group's mean, and it is zero for a
                        // group the merge dropped entirely. (acc[g].d is NaN for such a group, so GetShell above
                        // already declines it; this is the same statement made where it counts.)
                        blk_obs[blk][*shell] += static_cast<int>(acc[g].nh[0] + acc[g].nh[1]);
                        if (std::isfinite(merged_I[g]) && rs.n[g] > 0) {
                            auto &r = rmeas[g];
                            r.sum_abs_dev = rs.absdev[g]; r.sum_I = rs.sumI[g]; r.w_abs_dev = rs.wabsdev[g];
                            r.w_I = rs.wsumI[g]; r.sum_v = rs.sumv[g]; r.sum_v2 = rs.sumv2[g];
                            r.n = rs.n[g]; r.shell = *shell;
                        }
                    }
                });
                for (const auto &c : blk_obs)
                    for (int sh = 0; sh < n_shells; ++sh) sa[sh].total_obs += c[sh];
                did_gpu_rmeas = true;
            }
#endif
            if (!did_gpu_rmeas) {
                // The threads split the GROUPS, each walking a group's fulls over the group CSR, so every
                // group is still summed in index order; the observation counts are integers, so the
                // blocks may add theirs up in any split.
                const int nb = ReductionBlocks(n_groups, 512);
                std::vector<std::vector<int>> blk_obs(nb, std::vector<int>(n_shells, 0));
                ParallelBlocks(n_groups, nthreads, [&](int blk, int g0, int g1) {
                    for (int g = g0; g < g1; ++g) {
                        if (acc[g].d < d_floor) continue;
                        for (int p = fulls_group_start[g]; p < fulls_group_start[g + 1]; ++p) {
                            const int i = fulls_group_perm[p];
                            const Obs &o = fulls[i];
                            if (rejected_obs[i]) continue;   // outlier-rejected in the merge -> also out of R_meas
                            if (!frame_cell_ok[o.frame]) continue;
                            if (!(o.corr > 0.0f) || !std::isfinite(o.corr)) continue;
                            if (o.partiality < min_partiality) continue;
                            const float I_corr = o.I * o.corr, sigma_corr = o.sigma * o.corr;
                            if (!std::isfinite(I_corr) || !std::isfinite(sigma_corr) || sigma_corr <= 0.0f) continue;
                            const auto shell = shells.GetShell(o.d);
                            if (!shell || *shell < 0 || *shell >= n_shells) continue;
                            // Only what the merge kept counts towards multiplicity - see the GPU branch above.
                            // The R_meas accumulation below keeps its own, wider filter.
                            if (mf.group[i] == g && acc[g].nh[0] + acc[g].nh[1] > 0)   // usable_merge, not rejected
                                blk_obs[blk][*shell]++;
                            if (std::isfinite(merged_I[g])) {
                                auto &r = rmeas[g];
                                const double sc = CorrectedSigma(o, I_corr, sigma_corr);
                                const double v = 1.0 / (sc * sc);
                                const double dev = std::fabs(static_cast<double>(I_corr) - merged_I[g]);
                                r.sum_abs_dev += dev; r.sum_I += I_corr;
                                r.w_abs_dev += v * dev; r.w_I += v * I_corr; r.sum_v += v; r.sum_v2 += v * v;
                                r.n++; r.shell = *shell;
                            }
                        }
                    }
                }, 512);
                for (const auto &c : blk_obs)
                    for (int sh = 0; sh < n_shells; ++sh) sa[sh].total_obs += c[sh];
            }
            for (const auto &r : rmeas) {
                if (r.n < 2 || r.shell < 0 || r.shell >= n_shells) continue;
                double num, den;
                if (WeightedRmeasTerms(r.w_abs_dev, r.w_I, r.sum_v, r.sum_v2, num, den)) {
                    rmeas_num[r.shell] += num; rmeas_den[r.shell] += den;
                    rmeas_num_all += num; rmeas_den_all += den;
                }
                const double factor = std::sqrt(static_cast<double>(r.n) / (r.n - 1));
                urmeas_num[r.shell] += factor * r.sum_abs_dev; urmeas_den[r.shell] += r.sum_I;
                urmeas_num_all += factor * r.sum_abs_dev; urmeas_den_all += r.sum_I;
                // R_merge and R_pim on the same sums, unweighted as r_meas is: factor 1, and
                // sqrt(1/(n-1)) following Weiss (2001) J. Appl. Cryst. 34, 130-135.
                const double pim_factor = std::sqrt(1.0 / (r.n - 1));
                rmerge_num[r.shell] += r.sum_abs_dev; rmerge_num_all += r.sum_abs_dev;
                rpim_num[r.shell] += pim_factor * r.sum_abs_dev; rpim_num_all += pim_factor * r.sum_abs_dev;
            }
        }

        sub("st anomalous");
        // ---- Anomalous split (always, even when the merge is Friedel-averaged): for each acentric
        // reflection, the inverse-variance I(+)/I(-) from the SAME scaled fulls (so it never touches the
        // Friedel-merged IMEAN, scaling or error model above). Lets I(+)/I(-) and F(+)/F(-) be written by
        // default without scaling anomalously; a reflection with only one mate, or a centric, is left
        // without the split. Skipped for the P1 search pass, which has no use for it, and for a merge that
        // is not written. ----
        // SigAno = <|F(+)-F(-)|/sigma> as XDS reports it (see BijvoetDifferenceOverSigma), a mean over
        // the pairs of the standard report shells; mmCIF pdbx_absDiff_over_sigma_anomalous. NaN'd below
        // when there is no split.
        std::vector<double> sig_sum(n_shells, 0.0);
        std::vector<int> sig_pairs(n_shells, 0);
        // Measurability over the pairs with both hands measured: those with |dI| >= 3 sigma(dI) and each
        // hand at I >= 3 sigma.
        size_t sig_n = 0;
        std::vector<int> meas_num(n_shells, 0), meas_den(n_shells, 0);
        int meas_num_all = 0;
        // CCanom on the same shells, and over the whole range as one correlation (not a mean of shells), on the
        // Friedel-partner halves (anom_half_cc below); _obs on the observation halves, where a shell has no pair
        // with two partner groups.
        std::vector<CorrelationCoefficient> cc_anom_shell(n_shells), cc_anom_obs_shell(n_shells);
        CorrelationCoefficient cc_anom_overall, cc_anom_obs_overall;
        CorrelationCoefficient cc_anom_frames;   // cc_anom_frame_halves
        size_t cc_anom_n = 0;
        // The per-hand (FRIEDEL'S_LAW=FALSE) table, counted off the same accumulator: one row per
        // Bijvoet hand of an acentric reflection, one for a centric.
        struct HandAcc {
            int unique = 0, total_obs = 0, possible = 0;
            double sum_i_over_sigma = 0.0; int n_i_over_sigma = 0;
            double rmeas_num = 0.0, rmeas_den = 0.0;
            CorrelationCoefficient cc_half;
        };
        std::vector<HandAcc> ha(n_shells);
        CorrelationCoefficient ha_cc_overall;
        bool ha_measured = false;
        if (!for_search && full_stats) {
            const HKLKeyGenerator anom_keygen(/*merge_friedel=*/false, Group());
            const gemmi::GroupOps gops = Group().operations();
            // [hand][half]: hand 0 = I(+), 1 = I(-). The half sets are what CCanom needs - the anomalous
            // difference formed twice, once from each half of the observations - and their sums add back
            // to the whole-mate I(+)/I(-) that measurability and the export read, so there is one accumulation.
            // swI_cc/sw_cc: the same sums over the Friedel-partner halves (anom_half_cc below), which CCanom reads.
            struct AnomAcc {
                double swI[2][2] = {}; double sw[2][2] = {}; int32_t nh[2][2] = {};
                double swI_cc[2][2] = {}; double sw_cc[2][2] = {};
                int32_t h = 0, k = 0, l = 0; float d = NAN;
            };
            // The Friedel-merged key an observation lands on, and which hand it is, are properties of its
            // ASU GROUP, not of the observation - group_h/k/l is that group's SIGNED representative, so the
            // same reduction applied to it returns both. Reduce once per group (a few hundred thousand)
            // instead of once per observation (millions), and index a dense accumulator from there, which
            // is the rule ComputeAsuGroups states for itself. The hand only follows the group when the
            // merge distinguishes the hands; a Friedel-merged run holds both in one group and must ask.
            std::vector<int32_t> pair_of_group;
            std::vector<uint8_t> hand_of_group(merge_friedel ? 0 : n_groups, 0);
            std::vector<HKLKey> pair_hkl;
            {
                std::vector<HKLKey> group_pair(n_groups);
                std::vector<uint64_t> pair_key(n_groups);
                ParallelChunks(n_groups, ThreadsForWork(n_groups, nthreads), [&](int lo, int hi) {
                    for (int g = lo; g < hi; ++g) {
                        const HKLKey gk = anom_keygen(group_h[g], group_k[g], group_l[g]);
                        if (!merge_friedel) hand_of_group[g] = gk.plus ? 0 : 1;
                        group_pair[g] = HKLKey{gk.h, gk.k, gk.l, true};
                        pair_key[g] = group_pair[g].pack();
                    }
                });
                int n_pairs = 0;
                pair_of_group = NumberByFirstAppearance(pair_key, nthreads, n_pairs);
                pair_hkl.resize(n_pairs);
                for (int g = 0; g < n_groups; ++g)
                    pair_hkl[pair_of_group[g]] = group_pair[g];
            }
            std::vector<AnomAcc> anom(pair_hkl.size());
            if (own_table) anom_export.reserve(anom.size());
            // The half-sets CCanom needs are balanced within the MATE, not merely within the reflection:
            // it correlates one half's I(+)-I(-) against the other's, so each hand separately needs both
            // of its halves filled, and a mate left entirely in one half loses the whole pair rather than
            // half of it. So the cell here is (pair, hand), where the merge above used the reflection.
            // Each observation's cell on its own, so on all threads (the key generator is const).
            std::vector<int32_t> anom_cell(fulls.size(), -1);
            ParallelChunks(n_full, ThreadsForWork(fulls.size(), nthreads), [&](int lo, int hi) {
                for (int i = lo; i < hi; ++i) {
                    const Obs &o = fulls[i];
                    // As the merge saw it: its group written (an ice-ring band left out is not), and the
                    // observation not rejected.
                    if (!usable_merge(o) || !std::isfinite(merged_I[o.group]) || rejected_obs[i]) continue;
                    if (acc[o.group].d < d_floor) continue;
                    const int hand = merge_friedel ? (anom_keygen(o.h, o.k, o.l).plus ? 0 : 1)
                                                   : hand_of_group[o.group];
                    anom_cell[i] = pair_of_group[o.group] * 2 + hand;
                }
            });
            // The threads split the PAIRS, and each pair is summed over its fulls in index order: a pair
            // is one group, or with the hands merged separately two, and the fulls of each group are
            // already in index order (fulls_group_perm), so a pair of two is the merge of two such lists.
            const int n_pair = static_cast<int>(anom.size());
            std::vector<int32_t> pair_start(n_pair + 1, 0), pair_groups(n_groups);
            for (int g = 0; g < n_groups; ++g) ++pair_start[pair_of_group[g] + 1];
            for (int q = 0; q < n_pair; ++q) pair_start[q + 1] += pair_start[q];
            {
                std::vector<int32_t> fill(pair_start.begin(), pair_start.end() - 1);
                for (int g = 0; g < n_groups; ++g) pair_groups[fill[pair_of_group[g]]++] = g;
            }
            // The fulls of pair q in index order, into `out`.
            const auto fulls_of = [&](int q, std::vector<int32_t> &out) {
                out.clear();
                for (int k = pair_start[q]; k < pair_start[q + 1]; ++k) {
                    const int g = pair_groups[k];
                    out.insert(out.end(), fulls_group_perm.begin() + fulls_group_start[g],
                               fulls_group_perm.begin() + fulls_group_start[g + 1]);
                }
                if (pair_start[q + 1] - pair_start[q] > 1)
                    std::sort(out.begin(), out.end());
            };
            // The halves of each (pair, hand) cell, from the pair's fulls.
            std::vector<uint8_t> anom_half(fulls.size(), 0);
            ParallelBlocks(n_pair, nthreads, [&](int, int q0, int q1) {
                std::vector<int32_t> fulls_of_pair, member;
                for (int q = q0; q < q1; ++q) {
                    fulls_of(q, fulls_of_pair);
                    for (int cell = 2 * q; cell < 2 * q + 2; ++cell) {
                        member.clear();
                        for (const int i : fulls_of_pair)
                            if (anom_cell[i] == cell) member.push_back(i);
                        AssignHalvesOfMembers(obs_key, member.data(), static_cast<int>(member.size()), anom_half);
                    }
                }
            }, 512);
            // CCanom's halves deal each Friedel-PARTNER group whole: the observations of raw index h and of -h
            // in one sweep. On a rotation sweep the two are measured ~180 deg apart along the same path through
            // the crystal reversed, so their errors are correlated; dealt to opposite halves (as the
            // observation-level split above does) that shared error enters one half's I(+)-I(-) with + and the
            // other's with -, and drives the correlation negative whatever the signal. Read by CCanom only.
            // The key is hashed so that which group of a pair falls in half 0 does not follow |h|.
            std::vector<uint8_t> anom_half_cc(fulls.size(), 0);
            ParallelBlocks(n_pair, nthreads, [&](int, int q0, int q1) {
                std::vector<int32_t> fulls_of_pair, member;
                std::vector<uint64_t> partner_key;
                for (int q = q0; q < q1; ++q) {
                    fulls_of(q, fulls_of_pair);
                    member.clear();
                    partner_key.clear();
                    for (const int i : fulls_of_pair) {
                        if (anom_cell[i] < 0) continue;
                        const Obs &o = fulls[i];
                        const int first = o.h != 0 ? o.h : o.k != 0 ? o.k : o.l;
                        const int s = first < 0 ? -1 : 1;
                        const int sweep = frame_segment.empty() ? 0 : frame_segment[o.frame];
                        member.push_back(i);
                        partner_key.push_back(ObservationKey(s * o.h, s * o.k, s * o.l, sweep) * 0x9E3779B97F4A7C15ull);
                    }
                    AssignHalvesOfGroups(partner_key, member.data(), static_cast<int>(member.size()), anom_half_cc);
                }
            }, 512);
            // Several sweeps merged as one (segments): the anomalous difference allows each sweep a mean intensity
            // of its own (CombineSweepDifferences), from the pair's sums kept per sweep.
            const bool difference_first = segments.size() > 1;
            const auto sweep_sums_of = [&](const std::vector<int32_t> &fulls_of_pair, const std::vector<uint8_t> &half,
                                           std::vector<SweepBijvoetSums> &out) {
                out.assign(segments.size(), SweepBijvoetSums{});
                for (const int i : fulls_of_pair) {
                    const int cell = anom_cell[i];
                    if (cell < 0) continue;
                    const Obs &o = fulls[i];
                    const float I_corr = o.I * o.corr;
                    const float sigma_corr = CorrectedSigma(o, I_corr, o.sigma * o.corr);
                    if (!(sigma_corr > 0.0f) || !std::isfinite(sigma_corr)) continue;
                    const double w = ice_weight[o.group] / (static_cast<double>(sigma_corr) * sigma_corr);
                    SweepBijvoetSums &s = out[frame_segment[o.frame]];
                    s.sw[cell & 1][half[i]] += w;
                    s.swI[cell & 1][half[i]] += w * static_cast<double>(I_corr);
                }
            };
            // How far the sweeps' mean intensities scatter about each other, as r^2 = tau2 / I^2 by shell, from the
            // pairs that some two sweeps measured in both hands (SweepMidpointScatter). Every pair is binned, the
            // ones off the grid in its nearest shell; each block of pairs folds into its own slot, added in order.
            const auto tau_shell = [&](float d) {
                const auto s = shells.GetShell(d);
                return s ? *s : (d <= grid_d_min ? n_shells - 1 : 0);
            };
            // The midpoint of a pair's hands merged over all sweeps: tau is relative to it.
            const auto midpoint = [](const AnomAcc &a) {
                return 0.5 * ((a.swI[0][0] + a.swI[0][1]) / (a.sw[0][0] + a.sw[0][1])
                            + (a.swI[1][0] + a.swI[1][1]) / (a.sw[1][0] + a.sw[1][1]));
            };
            const int n_blocks = ReductionBlocks(n_pair, 512);
            std::vector<double> scatter_sum(difference_first ? n_blocks * n_shells : 0, 0.0), scatter_I2 = scatter_sum;
            ParallelBlocks(n_pair, nthreads, [&](int block, int q0, int q1) {
                std::vector<int32_t> fulls_of_pair;
                std::vector<SweepBijvoetSums> per_sweep;
                for (int q = q0; q < q1; ++q) {
                    fulls_of(q, fulls_of_pair);
                    for (const int i : fulls_of_pair) {
                        const int cell = anom_cell[i];
                        if (cell < 0) continue;
                        const Obs &o = fulls[i];
                        const float I_corr = o.I * o.corr;
                        const float sigma_corr = CorrectedSigma(o, I_corr, o.sigma * o.corr);
                        if (!(sigma_corr > 0.0f) || !std::isfinite(sigma_corr)) continue;
                        const double w = ice_weight[o.group] / (static_cast<double>(sigma_corr) * sigma_corr);
                        AnomAcc &a = anom[cell >> 1];
                        a.d = acc[o.group].d;
                        a.swI[cell & 1][anom_half[i]] += w * static_cast<double>(I_corr);
                        a.sw[cell & 1][anom_half[i]] += w;
                        a.nh[cell & 1][anom_half[i]]++;
                        a.swI_cc[cell & 1][anom_half_cc[i]] += w * static_cast<double>(I_corr);
                        a.sw_cc[cell & 1][anom_half_cc[i]] += w;
                    }
                    if (!difference_first) continue;
                    sweep_sums_of(fulls_of_pair, anom_half, per_sweep);
                    const MidpointScatter m = SweepMidpointScatter(per_sweep);
                    if (m.n == 0) continue;
                    const double mid = midpoint(anom[q]);
                    const int slot = block * n_shells + tau_shell(anom[q].d);
                    scatter_sum[slot] += m.sum;
                    scatter_I2[slot] += m.n * mid * mid;
                }
            }, 512);
            std::vector<double> r2(n_shells, 0.0);
            if (difference_first) {
                for (int sh = 0; sh < n_shells; ++sh) {
                    double sum = 0.0, I2 = 0.0;
                    for (int b = 0; b < n_blocks; ++b) {
                        sum += scatter_sum[b * n_shells + sh];
                        I2 += scatter_I2[b * n_shells + sh];
                    }
                    if (I2 > 0.0) r2[sh] = std::max(0.0, sum / I2);
                }
                if (own_table) {
                    std::string r;
                    for (const double x : r2) r += fmt::format(" {:.3f}", std::sqrt(x));
                    logger->Info("Anomalous differences of {} sweeps, each sweep's mean intensity free to sit off the "
                                 "others' by a fraction r of the intensity, by shell from low resolution:{}",
                                 segments.size(), r);
                }
            }
            // diff_first_cc: the same on the Friedel-partner halves, for CCanom.
            std::vector<DifferenceFirst> diff_first(difference_first ? n_pair : 0), diff_first_cc = diff_first;
            if (difference_first)
                ParallelBlocks(n_pair, nthreads, [&](int, int q0, int q1) {
                    std::vector<int32_t> fulls_of_pair;
                    std::vector<SweepBijvoetSums> per_sweep;
                    for (int q = q0; q < q1; ++q) {
                        fulls_of(q, fulls_of_pair);
                        const double mid = midpoint(anom[q]);
                        const double tau2 = r2[tau_shell(anom[q].d)] * mid * mid;
                        sweep_sums_of(fulls_of_pair, anom_half, per_sweep);
                        diff_first[q] = CombineSweepDifferences(per_sweep, tau2);
                        sweep_sums_of(fulls_of_pair, anom_half_cc, per_sweep);
                        diff_first_cc[q] = CombineSweepDifferences(per_sweep, tau2);
                    }
                }, 512);
            // The same differences with each FRAME dealt whole to one half (by its index, hashed), as the stills
            // merge deals its frames for its CCanom: a rotation merge and a stills merge of the same frames are
            // then scored alike (cc_anom_frame_halves). [hand * 2 + half]: sum of weights, then of weighted I.
            std::vector<std::array<double, 8>> frame_half(anom.size(), std::array<double, 8>{});
            for (size_t i = 0; i < fulls.size(); ++i) {
                const int cell = anom_cell[i];
                if (cell < 0) continue;
                const Obs &o = fulls[i];
                const float I_corr = o.I * o.corr;
                const float sigma_corr = CorrectedSigma(o, I_corr, o.sigma * o.corr);
                if (!(sigma_corr > 0.0f) || !std::isfinite(sigma_corr)) continue;
                const double w = ice_weight[o.group] / (static_cast<double>(sigma_corr) * sigma_corr);
                const uint64_t frame_hash = static_cast<uint64_t>(o.frame) * 0x9E3779B97F4A7C15ull;
                const int k = (cell & 1) * 2 + static_cast<int>(frame_hash >> 63);
                frame_half[cell >> 1][k] += w;
                frame_half[cell >> 1][4 + k] += w * static_cast<double>(I_corr);
            }
            // The per-hand table's rows: one mean per (pair, hand), or one per centric pair. Filled in
            // the pair walk below and read back by the R_meas walk after it; row_of_cell folds a
            // centric's two cells onto its single row.
            std::vector<float> row_mean(anom.size() * 2, NAN);
            std::vector<int32_t> row_shell(anom.size() * 2, -1), row_of_cell(anom.size() * 2);
            for (size_t c = 0; c < row_of_cell.size(); ++c) row_of_cell[c] = static_cast<int32_t>(c);
            // Whether each pair is centric, on its own, so on all threads: the test walks the group's
            // operations, and it is the costly part of the serial pair walk below.
            std::vector<uint8_t> pair_centric(anom.size());
            ParallelChunks(n_pair, ThreadsForWork(anom.size(), nthreads, 4096), [&](int lo, int hi) {
                for (int q = lo; q < hi; ++q)
                    pair_centric[q] = gops.is_reflection_centric(
                            gemmi::Op::Miller{pair_hkl[q].h, pair_hkl[q].k, pair_hkl[q].l}) ? 1 : 0;
            });
            for (size_t p = 0; p < anom.size(); ++p) {
                AnomAcc a = anom[p];
                a.h = pair_hkl[p].h; a.k = pair_hkl[p].k; a.l = pair_hkl[p].l;
                const uint64_t fkey = pair_hkl[p].pack();
                const bool centric = pair_centric[p] != 0;
                {
                    const auto hshell = shells.GetShell(a.d);
                    if (hshell && *hshell >= 0 && *hshell < n_shells) {
                        // One row of the per-hand table: its two CC1/2 halves put together. The halves
                        // are the anomalous ones - balanced within the MATE, as CCanom needs - so this
                        // CC1/2 is over the same halves as CCanom and is unweighted, where the
                        // Friedel-merged table above weights by the frame's scale factor.
                        auto add_row = [&](double sw0, double sw1, double swI0, double swI1,
                                           int n0, int n1, size_t row) {
                            const double sw = sw0 + sw1, swI = swI0 + swI1;
                            if (!(sw > 0.0)) return;
                            HandAcc &h = ha[*hshell];
                            h.unique++; h.total_obs += n0 + n1;
                            h.sum_i_over_sigma += (swI / sw) * std::sqrt(sw); h.n_i_over_sigma++;
                            if (sw0 > 0.0 && sw1 > 0.0) {
                                h.cc_half.Add(swI0 / sw0, swI1 / sw1);
                                ha_cc_overall.Add(swI0 / sw0, swI1 / sw1);
                            }
                            row_mean[row] = static_cast<float>(swI / sw);
                            row_shell[row] = *hshell;
                            ha_measured = true;
                        };
                        if (centric) {
                            add_row(a.sw[0][0] + a.sw[1][0], a.sw[0][1] + a.sw[1][1],
                                    a.swI[0][0] + a.swI[1][0], a.swI[0][1] + a.swI[1][1],
                                    a.nh[0][0] + a.nh[1][0], a.nh[0][1] + a.nh[1][1], 2 * p);
                            row_of_cell[2 * p + 1] = static_cast<int32_t>(2 * p);
                        } else {
                            add_row(a.sw[0][0], a.sw[0][1], a.swI[0][0], a.swI[0][1],
                                    a.nh[0][0], a.nh[0][1], 2 * p);
                            add_row(a.sw[1][0], a.sw[1][1], a.swI[1][0], a.swI[1][1],
                                    a.nh[1][0], a.nh[1][1], 2 * p + 1);
                        }
                    }
                }
                // Centrics have I(+)=I(-) by symmetry; leave them without an anomalous split.
                if (centric) continue;
                // Whole-mate sums: the two halves put back together. I(+)/I(-) and measurability are read
                // off these, so splitting the accumulation above changed neither.
                const double swp = a.sw[0][0] + a.sw[0][1], swm = a.sw[1][0] + a.sw[1][1];
                const double swIp = a.swI[0][0] + a.swI[0][1], swIm = a.swI[1][0] + a.swI[1][1];
                AnomExport ex;
                ex.np = a.nh[0][0] + a.nh[0][1];
                ex.nm = a.nh[1][0] + a.nh[1][1];
                if (swp > 0.0) { ex.Ip = static_cast<float>(swIp / swp); ex.sIp = static_cast<float>(1.0 / std::sqrt(swp)); }
                if (swm > 0.0) { ex.Im = static_cast<float>(swIm / swm); ex.sIm = static_cast<float>(1.0 / std::sqrt(swm)); }
                if (a.sw[0][0] > 0.0 && a.sw[0][1] > 0.0 && a.sw[1][0] > 0.0 && a.sw[1][1] > 0.0)
                    for (int h = 0; h < 2; ++h)
                        ex.half[h] = static_cast<float>(a.swI[0][h] / a.sw[0][h] - a.swI[1][h] / a.sw[1][h]);
                // The hands as written: merged over all observations, or - several sweeps - the difference
                // that allows each sweep its own mean, set about the same midpoint, with each hand carrying
                // half its variance (so sigma(I+)^2 + sigma(I-)^2 is the difference's). CCanom then
                // correlates halves formed the same way. wp, wm: each hand's weight 1/sigma^2.
                double Ip = swIp / swp, Im = swIm / swm, wp = swp, wm = swm;
                const DifferenceFirst *df = difference_first && std::isfinite(diff_first[p].d) ? &diff_first[p] : nullptr;
                if (df) {
                    const double mid = 0.5 * (Ip + Im);
                    Ip = mid + 0.5 * df->d; Im = mid - 0.5 * df->d;
                    wp = wm = 2.0 / df->var;
                    ex.Ip = static_cast<float>(Ip); ex.Im = static_cast<float>(Im);
                    ex.sIp = ex.sIm = static_cast<float>(1.0 / std::sqrt(wp));
                    if (std::isfinite(df->half[0]) && std::isfinite(df->half[1]))
                        for (int h = 0; h < 2; ++h) ex.half[h] = static_cast<float>(df->half[h]);
                }
                if (own_table && (std::isfinite(ex.Ip) || std::isfinite(ex.Im))) anom_export[fkey] = ex;
                // A pair outside the grid is outside the table, its overall line included: the fulls
                // hold every pair that was ingested, and the ones past the written range are not
                // the data these numbers describe.
                const auto shell = shells.GetShell(a.d);
                if (!shell || *shell < 0 || *shell >= n_shells) continue;
                if (swp > 0.0 && swm > 0.0) {
                    const double abs_di = std::fabs(Ip - Im);
                    const double sig_di = std::sqrt(1.0 / wp + 1.0 / wm);
                    ++sig_n;
                    meas_den[*shell]++;
                    if (abs_di >= 3.0 * sig_di && Ip >= 3.0 / std::sqrt(wp) && Im >= 3.0 / std::sqrt(wm)) {
                        meas_num[*shell]++; meas_num_all++;
                    }
                }
                // The observation halves: the anomalous difference measured twice, once per half, over the
                // pairs where all four cells were filled - which needs both mates measured at least twice.
                // SigAno is over these pairs, each hand taken as the mean of its two halves (as written,
                // where the difference allows each sweep its own mean); CCanom falls back to them.
                if (a.sw[0][0] > 0.0 && a.sw[0][1] > 0.0 && a.sw[1][0] > 0.0 && a.sw[1][1] > 0.0) {
                    double d_first  = a.swI[0][0] / a.sw[0][0] - a.swI[1][0] / a.sw[1][0];
                    double d_second = a.swI[0][1] / a.sw[0][1] - a.swI[1][1] / a.sw[1][1];
                    if (df && std::isfinite(df->half[0]) && std::isfinite(df->half[1])) {
                        d_first = df->half[0]; d_second = df->half[1];
                    }
                    double I_hand[2], sigma_hand[2];
                    for (int h = 0; h < 2; ++h) {
                        I_hand[h] = 0.5 * (a.swI[h][0] / a.sw[h][0] + a.swI[h][1] / a.sw[h][1]);
                        sigma_hand[h] = 0.5 * std::sqrt(1.0 / a.sw[h][0] + 1.0 / a.sw[h][1]);
                    }
                    if (df) {
                        I_hand[0] = Ip; I_hand[1] = Im;
                        sigma_hand[0] = 1.0 / std::sqrt(wp); sigma_hand[1] = 1.0 / std::sqrt(wm);
                    }
                    sig_sum[*shell] += BijvoetDifferenceOverSigma(I_hand[0], sigma_hand[0], I_hand[1], sigma_hand[1]);
                    sig_pairs[*shell]++;
                    cc_anom_obs_shell[*shell].Add(d_first, d_second);
                    cc_anom_obs_overall.Add(d_first, d_second);
                    ++cc_anom_n;
                }
                // CCanom on the Friedel-partner halves, formed as the observation halves' differences are
                // (several sweeps: each sweep its own mean). A pair needs two partner groups, each in both
                // hands. The half-set anomalous correlation following Evans & Murshudov (2013) Acta Cryst.
                // D69, 1204-1214; the partner-whole halves are this program's.
                if (a.sw_cc[0][0] > 0.0 && a.sw_cc[0][1] > 0.0 && a.sw_cc[1][0] > 0.0 && a.sw_cc[1][1] > 0.0) {
                    double d_first  = a.swI_cc[0][0] / a.sw_cc[0][0] - a.swI_cc[1][0] / a.sw_cc[1][0];
                    double d_second = a.swI_cc[0][1] / a.sw_cc[0][1] - a.swI_cc[1][1] / a.sw_cc[1][1];
                    if (difference_first && std::isfinite(diff_first_cc[p].half[0]) && std::isfinite(diff_first_cc[p].half[1])) {
                        d_first = diff_first_cc[p].half[0]; d_second = diff_first_cc[p].half[1];
                    }
                    cc_anom_shell[*shell].Add(d_first, d_second);
                    cc_anom_overall.Add(d_first, d_second);
                }
                if (const auto &f = frame_half[p]; f[0] > 0.0 && f[1] > 0.0 && f[2] > 0.0 && f[3] > 0.0)
                    cc_anom_frames.Add(f[4] / f[0] - f[6] / f[2], f[5] / f[1] - f[7] / f[3]);
            }
            // R_meas of the per-hand table: |I_i - <I>| against the row's own mean, over exactly the
            // observations the merge kept (anom_cell carries that filter), so an over-rejecting run
            // looks better here for the same reason it does in the table above.
            if (ha_measured) {
                std::vector<double> row_absdev(row_mean.size(), 0.0), row_sumI(row_mean.size(), 0.0);
                std::vector<int32_t> row_n(row_mean.size(), 0);
                // A pair's rows take only that pair's fulls, so the pairs go side by side, each walking
                // its fulls in index order.
                ParallelBlocks(n_pair, nthreads, [&](int, int q0, int q1) {
                    std::vector<int32_t> fulls_of_pair;
                    for (int q = q0; q < q1; ++q) {
                        fulls_of(q, fulls_of_pair);
                        for (const int i : fulls_of_pair) {
                            const int cell = anom_cell[i];
                            if (cell < 0) continue;
                            const int row = row_of_cell[cell];
                            if (!std::isfinite(row_mean[row])) continue;
                            const float I_corr = fulls[i].I * fulls[i].corr;
                            row_absdev[row] += std::fabs(static_cast<double>(I_corr) - row_mean[row]);
                            row_sumI[row] += I_corr; row_n[row]++;
                        }
                    }
                }, 512);
                for (size_t row = 0; row < row_mean.size(); ++row) {
                    if (row_n[row] < 2 || row_shell[row] < 0) continue;
                    const double factor = std::sqrt(static_cast<double>(row_n[row]) / (row_n[row] - 1));
                    ha[row_shell[row]].rmeas_num += factor * row_absdev[row];
                    ha[row_shell[row]].rmeas_den += row_sumI[row];
                }
                // The completeness denominator counted the same way: two per acentric, one per centric.
                if (reference_cell) {
                    std::vector<int> possible_hand(n_shells, 0);
                    PossiblePerShell(Group(), *reference_cell, grid_d_min, grid_d_max,
                                     shells, /*merge_friedel=*/false, possible_hand, nthreads);
                    for (int sh = 0; sh < n_shells; ++sh) ha[sh].possible = possible_hand[sh];
                }
            }
        }

        sub("st rest");
        MergeStatistics out;
        out.shells.resize(n_shells);
        for (int s = 0; s < n_shells; ++s) {
            auto &ss = out.shells[s];
            ss.mean_one_over_d2 = shell_mean_1_d2[s];
            ss.d_min = shell_min_res[s];
            ss.d_max = s == 0 ? d_max_label : shell_min_res[s - 1];
            ss.total_observations = sa[s].total_obs;
            ss.unique_reflections = sa[s].unique;
            ss.possible_unique_reflections = sa[s].possible;
            ss.mean_i_over_sigma = sa[s].n_i_over_sigma > 0 ? sa[s].sum_i_over_sigma / sa[s].n_i_over_sigma : 0.0;
            ss.cc_half = sa[s].cc_half.GetCC();
            ss.cc_half_internal = sa[s].cc_half_internal.GetCC();
            ss.cc_ref = NAN;
            ss.r_meas = urmeas_den[s] > 0.0 ? urmeas_num[s] / urmeas_den[s] : NAN;
            ss.r_meas_weighted = rmeas_den[s] > 0.0 ? rmeas_num[s] / rmeas_den[s] : NAN;
            ss.r_merge = urmeas_den[s] > 0.0 ? rmerge_num[s] / urmeas_den[s] : NAN;
            ss.r_pim = urmeas_den[s] > 0.0 ? rpim_num[s] / urmeas_den[s] : NAN;
            ss.abs_diff_over_sigma_anomalous = sig_pairs[s] > 0 ? sig_sum[s] / sig_pairs[s] : NAN;
            const CorrelationCoefficient &cc_anom = std::isfinite(cc_anom_shell[s].GetCC()) ? cc_anom_shell[s] : cc_anom_obs_shell[s];
            ss.cc_anom = cc_anom.GetCC();
            ss.cc_anom_pairs = cc_anom.GetN();
            ss.anomalous_measurability = meas_den[s] > 0 ? static_cast<double>(meas_num[s]) / meas_den[s] : NAN;
        }
        auto &overall = out.overall;
        double sum_ios = 0.0; int n_ios = 0;
        double sig_sum_all = 0.0;
        for (int s = 0; s < n_shells; ++s) {
            sig_sum_all += sig_sum[s];
            overall.total_observations += sa[s].total_obs;
            overall.unique_reflections += sa[s].unique;
            overall.possible_unique_reflections += sa[s].possible;
            sum_ios += sa[s].sum_i_over_sigma; n_ios += sa[s].n_i_over_sigma;
        }
        overall.mean_i_over_sigma = n_ios > 0 ? sum_ios / n_ios : 0.0;
        overall.cc_half = cc_half_overall.GetCC();
        overall.cc_half_internal = cc_half_internal_overall.GetCC();
        overall.cc_ref = NAN;
        overall.r_meas = urmeas_den_all > 0.0 ? urmeas_num_all / urmeas_den_all : NAN;
        overall.r_meas_weighted = rmeas_den_all > 0.0 ? rmeas_num_all / rmeas_den_all : NAN;
        overall.r_merge = urmeas_den_all > 0.0 ? rmerge_num_all / urmeas_den_all : NAN;
        overall.r_pim = urmeas_den_all > 0.0 ? rpim_num_all / urmeas_den_all : NAN;
        overall.abs_diff_over_sigma_anomalous = cc_anom_n > 0 ? sig_sum_all / cc_anom_n : NAN;
        const CorrelationCoefficient &cc_anom = std::isfinite(cc_anom_overall.GetCC()) ? cc_anom_overall : cc_anom_obs_overall;
        overall.cc_anom = cc_anom.GetCC();
        overall.cc_anom_pairs = cc_anom.GetN();
        overall.cc_anom_frame_halves = cc_anom_frames.GetCC();
        overall.anomalous_measurability = sig_n > 0 ? static_cast<double>(meas_num_all) / sig_n : NAN;

        // The per-hand presentation of the same merge (see AnomalousMergeStatistics). SigAno and
        // CCanom are pair quantities and read the same in either table, so they are carried over.
        if (ha_measured) {
            out.per_hand.measured = true;
            out.per_hand.shells.resize(n_shells);
            double ha_ios = 0.0, ha_rn = 0.0, ha_rd = 0.0; int ha_nios = 0;
            for (int sh = 0; sh < n_shells; ++sh) {
                MergeStatisticsShell &hs = out.per_hand.shells[sh];
                hs = out.shells[sh];   // the shell bounds, SigAno and CCanom of this same shell
                hs.total_observations = ha[sh].total_obs;
                hs.unique_reflections = ha[sh].unique;
                hs.possible_unique_reflections = ha[sh].possible;
                hs.mean_i_over_sigma = ha[sh].n_i_over_sigma > 0
                                       ? ha[sh].sum_i_over_sigma / ha[sh].n_i_over_sigma : 0.0;
                hs.cc_half = ha[sh].cc_half.GetCC();
                hs.r_meas = ha[sh].rmeas_den > 0.0 ? ha[sh].rmeas_num / ha[sh].rmeas_den : NAN;
                hs.r_meas_weighted = NAN;
                hs.r_merge = NAN;   // not formed per hand
                hs.r_pim = NAN;
                out.per_hand.overall.total_observations += ha[sh].total_obs;
                out.per_hand.overall.unique_reflections += ha[sh].unique;
                out.per_hand.overall.possible_unique_reflections += ha[sh].possible;
                ha_ios += ha[sh].sum_i_over_sigma; ha_nios += ha[sh].n_i_over_sigma;
                ha_rn += ha[sh].rmeas_num; ha_rd += ha[sh].rmeas_den;
            }
            MergeStatisticsShell &ho = out.per_hand.overall;
            ho.d_min = overall.d_min; ho.d_max = overall.d_max;
            ho.mean_i_over_sigma = ha_nios > 0 ? ha_ios / ha_nios : 0.0;
            ho.cc_half = ha_cc_overall.GetCC();
            ho.r_meas = ha_rd > 0.0 ? ha_rn / ha_rd : NAN;
            ho.abs_diff_over_sigma_anomalous = overall.abs_diff_over_sigma_anomalous;
            ho.cc_anom = overall.cc_anom;
            ho.cc_anom_pairs = overall.cc_anom_pairs;
            ho.anomalous_measurability = overall.anomalous_measurability;
        }
        if (own_table && std::isfinite(overall.abs_diff_over_sigma_anomalous))
            logger->Info("Anomalous signal SigAno = {:.2f} ({} acentric pairs split in both hands), CCanom = {:.3f} "
                        "({} pairs)", overall.abs_diff_over_sigma_anomalous, cc_anom_n, overall.cc_anom,
                        overall.cc_anom_pairs);
        return out;
    };

    float sd_min = std::numeric_limits<float>::max(), sd_max = 0.0f;
    for (const auto &m : result.merged) {
        if (!std::isfinite(m.d) || m.d <= 0.0f) continue;
        if (effective_d_min && m.d < *effective_d_min) continue;
        sd_min = std::min(sd_min, m.d); sd_max = std::max(sd_max, m.d);
    }
    // Nothing (or one resolution) merged: no rocking event of the lattice made a full reflection, which
    // is what a lattice that does not describe the frames ends in.
    if (!(sd_min < sd_max && sd_min > 0.0f))
        throw JFJochException(JFJochExceptionCategory::InputParameterInvalid,
                              fmt::format("nothing to merge ({} merged reflections): no rocking event of "
                                          "the lattice was recorded whole enough to make a full reflection, so "
                                          "the lattice probably does not describe these frames",
                                          result.merged.size()));
    // The completeness denominator is counted over the range the run DECLARES, not the range that
    // survived: the shell grid shares its bounds (so nothing is enumerated outside a shell) and runs
    // to the declared low-resolution limit, or over the whole sphere - 1/d^2 down to 0, spelled as an
    // infinite d_max - when no limit was declared. Reflections the beam stop, a mask or the limit ate
    // then count as missing. The high end stays the finest d reached. See MergeStats in Merge.cpp.
    const float d_min_pad = sd_min * 0.999f;
    const float d_max_declared = std::numeric_limits<float>::infinity();
    // The innermost shell is labelled by the bound it reaches, except when that bound is infinite
    // and the coarsest reflection measured is the only finite thing to say.
    const float d_max_label = std::isfinite(d_max_declared) ? d_max_declared : sd_max;
    result.statistics = statistics_over(result.merged, d_min_pad, d_max_declared, d_max_label,
                                        effective_d_min.value_or(0.0), true);
    MergeStatistics &out = result.statistics;
    out.overall.d_min = sd_min; out.overall.d_max = sd_max;

    // Radiation-damage monitor (measured before any correction by MeasureRadiationDamageB): carry the
    // first->last relative-B change and the per-batch curve into the reported statistics / mmCIF.
    out.n_observations_rejected = reject_count;
    out.n_reflections_rejected_overloaded = static_cast<size_t>(fulls_dropped_overloaded);
    for (size_t j = 0; j < wilson.rejected.size(); ++j) {
        if (!wilson.rejected[j]) continue;
        const Obs &o = fulls[wilson_full[j]];
        if (effective_d_min && o.d < *effective_d_min) continue;
        // A joint merge's fulls hold the beam direction in px/py (RefineAbsorptionJoint), not a detector position.
        const float x_px = segments.empty() ? o.px : NAN, y_px = segments.empty() ? o.py : NAN;
        out.wilson_rejected.push_back({o.h, o.k, o.l, o.d, wilson.e2[j], o.image_number, x_px, y_px});
    }
    out.radiation_damage_delta_b = rad_damage_delta_b;
    out.radiation_damage_b_batch = rad_damage_b_batch;
    out.radiation_damage_batch_deg = rad_damage_batch_deg;
    out.sweep_quality = sweep_quality;

    // The reference-range table (--report-resolution): the reflections the run KEPT, binned over the
    // reference range instead of the run's own. Nothing past the run's own cut is merged into it -
    // the run decided those reflections are not signal, and a table that read them anyway would
    // describe data the run's output does not contain - so where the reference range is finer than
    // the cut its outer shells are empty and the overall numbers are over what was kept. The ISa is
    // the error model refitted on the samples of exactly that table, in XDS's convention, so it can
    // be read against a program that was run at that range; report-only, and fitted last because
    // nothing after it reads the model.
    if (report_range && full_stats && !for_search) {
        const float d_lo = static_cast<float>(report_range->d_min);
        const float d_hi = static_cast<float>(report_range->d_max);
        float in_min = std::numeric_limits<float>::max(), in_max = 0.0f;
        for (const auto &m : result.merged) {
            if (!std::isfinite(m.d) || m.d <= d_lo || m.d > d_hi) continue;
            in_min = std::min(in_min, m.d); in_max = std::max(in_max, m.d);
        }
        MergeStatistics ref = statistics_over(result.merged, d_lo, d_hi, std::isfinite(d_hi) ? d_hi : in_max,
                                              effective_d_min.value_or(0.0), false);
        ref.overall.d_min = in_min < in_max ? in_min : 0.0f;
        ref.overall.d_max = in_max;
        result.reference_statistics = std::move(ref);

        std::vector<Sample> pool;
        pool.reserve(samples.size());
        for (const auto &s : samples)
            if (s.d > d_lo && s.d <= d_hi && !(effective_d_min && s.d < *effective_d_min))
                pool.push_back(s);
        error_model_active = false;   // a pool too small to fit leaves no model, not the run's own
        FitMergeErrorModel(pool);
        if (error_model_active && error_model_b_resolved)
            result.reference_isa = ToXdsErrorModel(error_model_a, error_model_b).isa;
    }

    // Attach the per-reflection anomalous split so the writer can emit I(+)/I(-) by default (each merged
    // reflection maps to its Friedel-ASU key; in an anomalous merge both mates map to the same key).
    if (!anom_export.empty()) {
        const HKLKeyGenerator anom_keygen(/*merge_friedel=*/false, Group());
        for (auto &r : result.merged) {
            const HKLKey ak = anom_keygen(r.h, r.k, r.l);
            const auto it = anom_export.find(HKLKey{ak.h, ak.k, ak.l, true}.pack());
            if (it == anom_export.end()) continue;
            r.I_plus = it->second.Ip; r.sigma_plus = it->second.sIp;
            r.I_minus = it->second.Im; r.sigma_minus = it->second.sIm;
            r.n_plus = it->second.np; r.n_minus = it->second.nm;
            r.anom_half[0] = it->second.half[0]; r.anom_half[1] = it->second.half[1];
        }
    }

    // French-Wilson amplitudes for IMEAN and (now that they are attached) each Bijvoet hand.
    if (full_stats && french_wilson) {
        FrenchWilsonOptions fw_opts;
        fw_opts.num_threads = static_cast<int>(nthreads);
        ApplyFrenchWilson(result.merged, Group(), fw_opts);
    }

    if (isa_bootstrap.valid()) {
        const auto ci = isa_bootstrap.get();
        if (ci && ci->high > 0.0) {
            result.isa_low = 1.0 / std::sqrt(ci->high);
            result.isa_high = ci->low > 0.0 ? 1.0 / std::sqrt(ci->low) : INFINITY;
        }
        if (std::isfinite(result.isa_low)) {
            if (std::isfinite(result.isa_high))
                logger->Info("ISa by bootstrap over the reflections: {:.1f}, 95% interval {:.1f}-{:.1f}",
                             result.isa, result.isa_low, result.isa_high);
            else
                logger->Info("ISa by bootstrap over the reflections: b reaches zero inside its 95% interval, "
                             "ISa >= {:.1f}", result.isa_low);
        }
    }
    logger->Info("Merge complete ({} unique reflections)", result.merged.size());
    return result;
}

namespace {
    // Whether the per-frame scale is fitted on the partials, given the merge made both ways: with the
    // partials scaled (with) and from the fulls alone (without). The prior - the count of rocking events
    // per frame - stands unless the merge it picks has no resolved error model while the other has: an
    // ISa whose b is not resolved from zero means the strong equivalents do not even agree to within a
    // systematic error that can be measured, which is a scale that failed, not a judgement call.
    // Comparing two resolved ISa values is NOT a test of the scale: on a small-molecule sweep of six
    // rocking events per frame the partials' scale read ISa 10.5 against 8.7 from the fulls alone, and
    // SHELXL R1 0.105 against 0.062 - the partiality-model error the partial scale takes up is shared by
    // symmetry mates measured at the same rocking geometry, so their agreement cannot see it.
    //
    // Resolved is either test saying so: the bin fit's b two standard errors clear of zero, or the
    // bootstrap over the reflections bounding ISa from above. The bin fit alone reads a b too small for
    // its 16 bins to measure exactly as it reads one that failed, so a merge that got BETTER - a sweep
    // whose dead second half had been removed, its ISa bounded on both sides by the bootstrap - was
    // taken for a failed scale, and the fulls-alone arm, with nothing resolved either, won by default.
    bool ErrorModelResolved(const RotationScaleMerge::Result &r) {
        return (r.isa_resolved || std::isfinite(r.isa_high)) && std::isfinite(r.isa) && r.isa > 0.0;
    }

    bool PartialScalingWins(const RotationScaleMerge::Result &with, const RotationScaleMerge::Result &without,
                            bool prior) {
        const bool w_ok = ErrorModelResolved(with);
        const bool o_ok = ErrorModelResolved(without);
        const bool prior_ok = prior ? w_ok : o_ok;
        const bool other_ok = prior ? o_ok : w_ok;
        return prior_ok || !other_ok ? prior : !prior;
    }
}   // namespace

RotationScaleMerge::Result RotationScaleMerge::Run(bool for_search, bool full_stats,
                                                  bool measure_cc_before_corrections,
                                                  const gemmi::SpaceGroup *group) {
    const ScopedGpuPin pin(gpu_device);   // see IngestHost
    run_group = group;
    struct ClearGroup { const gemmi::SpaceGroup *&g; ~ClearGroup() { g = nullptr; } } clear_group{run_group};
    // See TakenOut. Once, and only on a merge in the experiment's own group that may be written.
    const bool may_take_out_here = may_take_out && taken_out.frames.empty() && group == nullptr && full_stats
                                   && !for_search && segments.empty();
    flagged_stretches.clear();
    held_out_open = may_take_out_here && !stretches_decided;
    struct CloseHeldOut { bool &open; ~CloseHeldOut() { open = false; } } close_held_out{held_out_open};
    Result r;
    try {
        r = RunChoice(for_search, full_stats, measure_cc_before_corrections);
    } catch (const JFJochException &e) {
        // A search merge of the well-measured observations alone (search_min_zeta) that merged nothing: on a
        // wedge of a degree or two every reflection can cross the Ewald sphere near-tangentially, and the
        // preference for the others then leaves no data at all. The search is made on every observation.
        if (!for_search || !(search_min_zeta > 0.0) || e.Category() != JFJochExceptionCategory::InputParameterInvalid)
            throw;
        logger->Info("Space-group search: nothing merged from the observations with |zeta| >= {:.2f} alone - "
                     "searched on all of them", search_min_zeta);
        const double zeta = search_min_zeta;
        search_min_zeta = 0.0;
        r = RunChoice(for_search, full_stats, measure_cc_before_corrections);
        search_min_zeta = zeta;
    }
    // The quality guard compares this CC1/2 with a pass that kept the stretch: it stays the first merge's.
    const double cc_before = r.cc_half_before_corrections;
    if (may_take_out_here && !r.statistics.sweep_quality.removed_stretches.empty()) {
        held_out_open = false;
        const auto removed = r.statistics.sweep_quality.removed_stretches;
        const auto cost = removed_stretch_cost;
        int64_t n = 0;
        for (const auto &v : TakeOut(removed, cost))
            n += static_cast<int64_t>(v.size());
        logger->Info("The merge removed {} stretch(es) whole: their {} reflections are taken out of the data and "
                     "the sweep is scaled again from the start without them", removed.size(), n);
        run_group = group;
        r = RunChoice(for_search, full_stats, measure_cc_before_corrections);
        r.cc_half_before_corrections = cc_before;
    } else if (held_out_open && !flagged_stretches.empty()) {
        // The stretches the per-image channels flagged that the merge kept, as a hypothesis decided late: the
        // merge that keeps them against the sweep scaled again from the start without them, judged on the
        // observations outside them, which both merges hold (HeldOutAgreementTerms). Kept, a stretch is judged
        // by delta-CC1/2 on the merge it is part of - its scale, its decay, every correction fitted with it in,
        // and after the outlier test has taken out its observations that disagree most - and on a weak sweep
        // that reading changes sign from one merge of the same data to the next; nor can it see a stretch a
        // decay slope has absorbed, or one in a merge whose per-frame scale comes from the fulls alone, where the
        // per-image channels are not read at all. Here the stretch is out of every fit, and what is compared is
        // how well each merge predicts measurements neither was made from.
        stretches_decided = true;
        std::vector<std::pair<int, int>> stretches = flagged_stretches;
        std::sort(stretches.begin(), stretches.end());
        std::vector<std::pair<int, int>> merged_stretches;
        for (const auto &s : stretches) {
            if (!merged_stretches.empty() && s.first <= merged_stretches.back().second + 1)
                merged_stretches.back().second = std::max(merged_stretches.back().second, s.second);
            else
                merged_stretches.push_back(s);
        }
        int n_flagged = 0;
        for (const auto &[f0, f1] : merged_stretches)
            n_flagged += f1 - f0 + 1;
        if (n_flagged >= n_frames) {
            // Every frame flagged: without them there is nothing left to be the other hypothesis.
            logger->Info("Every frame is in a stretch the per-image channels flagged - kept, there is no sweep "
                         "without them to compare");
            held_out_obs = {};
            return r;
        }
        std::vector<HeldOutObservation> keep = std::move(held_out_obs);
        // The stretch's own observations, against what the rest of the data predicts for them: a stretch whose
        // measurements disagree with the rest beyond how much the rest disagrees with itself is bad data, however
        // little it moves the merged intensities the rest is predicted by - it is taken out rather than kept at a
        // weight that hides it.
        const auto [terms_rest, terms_stretch] = StretchAgreementTerms(keep);
        const MergeAgreement own = CompareMergeAgreement(terms_rest, terms_stretch, nthreads).r_meas;
        const bool disagrees = own.value[1] > own.value[0] + 2.0 * own.se_diff;
        stretch_hypothesis = merged_stretches;
        auto reflections = TakeOut(merged_stretches,
                                   std::vector<std::pair<double, double>>(merged_stretches.size(), {NAN, NAN}));
        run_group = group;
        // Without them the sweep may have too little left to merge at all: then they stay.
        std::optional<Result> without;
        try {
            without = RunChoice(for_search, full_stats, measure_cc_before_corrections);
        } catch (const JFJochException &e) {
            // Out of memory is not a reading of the data: the stretches stay, untested.
            if (e.Category() == JFJochExceptionCategory::GPUCUDAError
                || e.Category() == JFJochExceptionCategory::MemAllocFailed)
                logger->Warning("The sweep without the stretches the per-image channels flagged is not tested, its "
                                "merge ran out of resources ({})", e.what());
            else
                logger->Info("Without the stretches the per-image channels flagged there is no merge ({})", e.what());
        }
        stretch_hypothesis.clear();
        held_out_open = false;
        // Judged on every reflection with two observations outside the stretches, as one number: the damage a
        // stretch does can sit in any shell (an ice ring, a powder ring), so no part of the range has a veto.
        MergeAgreement m;
        if (without) {
            const auto [terms_keep, terms_without] = HeldOutAgreementTerms(std::move(keep), std::move(held_out_obs));
            m = CompareMergeAgreement(terms_keep, terms_without, nthreads).r_meas;
        }
        held_out_obs = {};
        const bool take_out = without && (m.value[1] < m.value[0] - 2.0 * m.se_diff || disagrees);
        std::string list;
        for (const auto &[f0, f1] : merged_stretches)
            list += fmt::format("{}{}-{}", list.empty() ? "" : ", ", f0, f1);
        if (without)
            logger->Info("Frames {}, flagged by the per-image channels and kept by the merge: {} - R_meas of the "
                         "observations outside them about the mean of the others {:.4f} with them, {:.4f} with the "
                         "sweep scaled again without them (se of the difference {:.4f}, {} reflections); R_meas of "
                         "their own observations about the mean of those outside them {:.4f}, of those outside "
                         "{:.4f} (se of the difference {:.4f}, {} reflections)", list,
                         take_out ? "taken out" : "kept", m.value[0], m.value[1], m.se_diff, m.n, own.value[1],
                         own.value[0], own.se_diff, own.n);
        else
            logger->Info("Frames {}, flagged by the per-image channels and kept by the merge: kept - no merge "
                         "without them to compare", list);
        if (take_out) {
            r = std::move(*without);
        } else {
            PutBack(reflections);
            run_group = group;
            r = RunChoice(for_search, full_stats, measure_cc_before_corrections);
        }
        r.cc_half_before_corrections = cc_before;
    }
    return r;
}

std::vector<ReflectionVector> RotationScaleMerge::TakeOut(const std::vector<std::pair<int, int>> &stretches,
                                                                 const std::vector<std::pair<double, double>> &cost) {
    taken_out.stretches = stretches;
    taken_out.cost = cost;
    taken_out.scale = sweep_scale;
    taken_out.cc = sweep_cc;
    taken_out.frames.assign(n_frames, 0);
    std::vector<ReflectionVector> out(n_frames);
    for (const auto &[f0, f1] : stretches)
        for (int f = f0; f <= f1; ++f) {
            taken_out.frames[f] = 1;
            out[f] = std::move(partials_out[f].reflections);
            partials_out[f].reflections.clear();
        }
    partial_loop_memos.clear();   // each holds the corr of every partial ingested before
    IngestAgain();
    return out;
}

void RotationScaleMerge::PutBack(std::vector<ReflectionVector> &reflections) {
    for (int f = 0; f < n_frames; ++f)
        if (taken_out.frames[f])
            partials_out[f].reflections = std::move(reflections[f]);
    taken_out = {};
    partial_loop_memos.clear();
    IngestAgain();
}

void RotationScaleMerge::IngestAgain() {
    // The mosaicity the first ingest read, not what the merges since wrote back over it (FinalizePerFrameScale): a
    // smoothed width smoothed again, and none on a frame a merge did not scale. Re-read, it gave the partials other
    // partialities than the merges before had, so a merge made again differed from them in more than its frames.
    for (size_t f = 0; f < ingested_mosaicity.size(); ++f)
        partials_out[f].mosaicity_deg = ingested_mosaicity[f];
    Ingest();
}

RotationScaleMerge::Result RotationScaleMerge::RunChoice(bool for_search, bool full_stats,
                                                        bool measure_cc_before_corrections) {
    // Pre-combined fulls: there are no partials to fit a scale on, and every event is one frame.
    if (!segments.empty()) {
        scale_partials_choice = false;
        rocking_event_frames_at_start = 1;
        rocking_events_at_start = n_partials_obs;
    }
    // Whether a frame's scale can be fitted on its partials depends on whether the partials tell a change
    // of scale from an error of the partiality model. The count of rocking events per frame is the prior
    // (MIN_EVENTS_PER_FRAME_SCALE_PARTIALS), but the counts overlap between small molecules (2.6-43) and
    // proteins (4.8-900): a weak protein at 36 events per frame scaled from its fulls alone had no
    // resolved error model at all (ISa 21 with the partials scaled). So the first merge on this ingest
    // that is not a space-group search is made both ways, and the prior stands unless its merge failed
    // where the other did not (PartialScalingWins); later merges keep that choice. A search merge is in
    // P1 or a subgroup, where a reflection has two or three observations, so it takes the prior. The arm
    // returned is the one run last, so that every per-pass state the merge leaves behind is that arm's.
    //
    // Where the prior is to scale the partials and that merge resolves its error model, the other arm
    // cannot change the choice, so it is not made. Every arm starts from G = 1 (RunArm), so the merge
    // is the one the pair would have returned.
    if (rocking_event_frames_at_start < 0)
        rocking_event_frames_at_start = RockingEventFrames(&rocking_events_at_start);
    const double events_per_frame = n_frames > 0 ? static_cast<double>(rocking_events_at_start) / n_frames : 0.0;
    const bool prior = events_per_frame >= MIN_EVENTS_PER_FRAME_SCALE_PARTIALS;
    if (for_search && !scale_partials_choice)
        return RunArm(prior, for_search, full_stats, measure_cc_before_corrections);
    if (!scale_partials_choice && prior) {
        Result with = RunArm(true, for_search, full_stats, measure_cc_before_corrections);
        if (ErrorModelResolved(with)) {
            scale_partials_choice = true;
            logger->Info("Per-frame scale: fitted on the partials ({:.1f} rocking events per frame) - ISa {:.1f} "
                        "with the partials scaled; the fulls-alone merge is made only when this one has no "
                        "resolved error model", events_per_frame, with.isa);
            return with;
        }
    }
    if (!scale_partials_choice) {
        Result without = RunArm(false, for_search, full_stats, measure_cc_before_corrections);
        Result with = RunArm(true, for_search, full_stats, measure_cc_before_corrections);
        scale_partials_choice = PartialScalingWins(with, without, prior);
        logger->Info("Per-frame scale: {} ({:.1f} rocking events per frame) - ISa {:.1f}{} with the partials "
                    "scaled, {:.1f}{} from the fulls alone",
                    *scale_partials_choice ? "fitted on the partials" : "from the fulls alone",
                    events_per_frame, with.isa, with.isa_resolved ? "" : " (unresolved)",
                    without.isa, without.isa_resolved ? "" : " (unresolved)");
        if (*scale_partials_choice)
            return with;
    }
    return RunArm(*scale_partials_choice, for_search, full_stats, measure_cc_before_corrections);
}

RotationScaleMerge::Result RotationScaleMerge::RunArm(bool scale_partials, bool for_search, bool full_stats,
                                                     bool measure_cc_before_corrections) {
    TimingMark arm_mark(*logger, scale_partials ? "rsm arm (partials scaled)" : "rsm arm (fulls alone)");
    run_counts = {};
    HKLKeyGenerator keygen(merge_friedel, Group());

    // Start from the corr Ingest built, so this pass runs the scaling_iter iterations it was asked for
    // rather than continuing the previous pass's (see the header).
    {
        bool restored_on_gpu = false;
#ifdef JFJOCH_USE_CUDA
        if (gpu_active_) {
            // The device's copy is the working one on this path; the only host code that reads a
            // partial's corr is the CPU combine, and that takes its own download just before it runs.
            gpu_->SetCorr(corr_ingested.data());
            restored_on_gpu = true;
        }
#endif
        // The CPU partial scaling below writes every partial's corr when it is done, from a copy it starts
        // off corr_ingested itself, and nothing between here and there reads corr - so there the restore
        // is not made, which saves a pass over the partials to set four bytes of each.
        if (!restored_on_gpu && !scale_partials)
            ParallelChunks(static_cast<int>(partials.size()), ThreadsForWork(partials.size(), nthreads),
                           [&](int lo, int hi) {
                for (int i = lo; i < hi; ++i) partials[i].corr = corr_ingested[i];
            });
    }

    // ... and from G = 1, so that no merge starts from another's scales. A frame this merge does not
    // fit would otherwise keep the G an earlier merge fitted it with, and the fulls' CC1/2 weight
    // reads it (frame_scale_fulls): the merge would depend on which merges ran before it on this
    // engine, and two merges could not run side by side on two engines with the same result.
    std::fill(g_partial.begin(), g_partial.end(), 1.0);

    TimingMark section_mark(*logger, "rsm scale partials and filter frames");
    // --- 1. Per-frame partial scaling (Rotation model, per-image G only). ---
    const int n_groups = ComputeAsuGroups(keygen);   // one ASU grouping, shared by partials and fulls
    std::vector<double> partial_mean;
    bool scaled_on_gpu = false;

    // The smoothing window (--smooth-g, XDS DELPHI-like), applied inside both scaling loops - and
    // never narrower than SMOOTH_G_MIN_ROCKING_EVENTS rocking curves. Within one rocking curve a
    // change of scale and an error of the partiality model are the same thing, so a window that
    // holds only a curve or two fits the model's error as scale: measured on a fine-sliced
    // small-molecule sweep whose curves span 17 frames, the 5 deg window (a curve and a half) let
    // the loop walk to a 140x spread of scales across the sweep, three curves to 25x, six curves to
    // a settled 6x. On protein data at ordinary mosaicity 5 deg already holds ten or more curves and
    // the floor changes nothing.
    const auto s = x.GetScalingSettings();
    const double smooth_g_deg = s.GetSmoothGDegrees();
    const auto gonio = x.GetGoniometer();
    const double osc_deg = gonio ? std::fabs(gonio->GetIncrement_deg()) : 0.0;
    int smooth_window = 1;
    if (smooth_g_deg > 0.0 && osc_deg > 1e-6) {
        if (rocking_event_frames_at_start < 0)
            rocking_event_frames_at_start = RockingEventFrames(&rocking_events_at_start);
        smooth_window = std::max(static_cast<int>(std::lround(smooth_g_deg / osc_deg)),
                                 SMOOTH_G_MIN_ROCKING_EVENTS * rocking_event_frames_at_start);
        if (smooth_window % 2 == 0) ++smooth_window;
        logger->Info("Per-frame scale smoothing window: {} frames ({:.1f} deg; {} deg asked, rocking "
                    "curves span {} frames)", smooth_window, smooth_window * osc_deg, smooth_g_deg,
                    rocking_event_frames_at_start);
    }
    // Without partial scaling (see Run) every frame keeps G = 1 here and its scale comes from the fulls
    // alone (scale-fulls below).
    ScalingLoopOutcome partial_loop;
#ifdef JFJOCH_USE_CUDA
    if (gpu_active_ && scale_partials) {
        // The scaling loop runs on the GPU one iteration per call, and corr stays RESIDENT across
        // scaling -> smooth-G -> CC -> combine (and across passes, exactly as the old host round-trip
        // did). Only the per-frame G/scaled come back after each iteration, for the gauge pin and the
        // step test; the pin goes back down as a per-frame factor on corr. A frame the kernel did not
        // fit this iteration keeps the G it had (its corr was left where it was).
        std::vector<double> g_dev(n_frames);
        std::vector<uint8_t> scaled_dev(n_frames);
        partial_loop = RunScalingLoop("partials", g_partial, frame_count, smooth_window,
                                      [&] {
            gpu_->ScalePartials(1, min_partiality, d_min_limit.has_value());
            gpu_->GetG(g_dev.data(), scaled_dev.data());
            for (int f = 0; f < n_frames; ++f)
                if (scaled_dev[f]) g_partial[f] = g_dev[f];
            frame_scaled_scratch = scaled_dev;
        }, [&](const std::vector<uint8_t> &apply, const std::vector<double> &ratio) {
            gpu_->SmoothCorr(apply.data(), ratio.data());
        });
        scaled_on_gpu = true;
    }
#endif
    if (!scale_partials) {
        frame_scaled_scratch.assign(n_frames, 1);
        partial_loop.converged = true;
    } else if (!scaled_on_gpu) {
        const PartialLoopKey key{Group().xhm(), merge_friedel, d_min_limit, d_max_scale,
                                 min_partiality, smooth_window, scaling_iter};
        const auto memo = std::find_if(partial_loop_memos.begin(), partial_loop_memos.end(),
                                       [&](const PartialLoopMemo &m) { return m.key == key; });
        if (memo != partial_loop_memos.end()) {
            const PartialLoopMemo &m = *memo;
            partial_loop = m.outcome;
            frame_scaled_scratch = m.fitted;
            for (int f = 0; f < n_frames; ++f)
                if (m.fitted[f]) g_partial[f] = m.g[f];
            ParallelChunks(static_cast<int>(partials.size()), ThreadsForWork(partials.size(), nthreads),
                           [&](int lo, int hi) {
                for (int i = lo; i < hi; ++i) partials[i].corr = m.corr[i];
            });
            logger->Info("Per-frame scaling (partials): the same grouping and settings as an earlier merge, "
                        "so its {} iterations stand", partial_loop.iterations);
        } else {
            // The loop works on its own compact copy of the partials (ScalingRef and ScalingFit in the
            // header) and hands corr back to them when it is done. scaling_index[q] is the partial at
            // position q of the copy: first the partials a group mean can take in - in a group and not
            // below the partiality floor (ReferenceWeight's fixed tests) - group by group in the CSR's
            // order, then all the others in index order. The means walk only the first part: a partial
            // they would skip in any case adds nothing to a sum, so leaving it out of the walk changes no
            // sum, and on a fine-sliced sweep half of the partials are rocking-curve tails below the floor.
            const int n_partials = static_cast<int>(partials.size());
            const size_t partial_threads = ThreadsForWork(partials.size(), nthreads);
            // Taken once, in index order, so that the walks over the CSR below gather one byte a partial
            // rather than its record.
            FillVector<uint8_t> in_ref(n_partials);
            ParallelChunks(n_partials, partial_threads, [&](int lo, int hi) {
                for (int i = lo; i < hi; ++i)
                    in_ref[i] = partial_group[i] >= 0 && !(partials[i].partiality < min_partiality) ? 1 : 0;
            });
            auto in_reference = [&](int i) { return in_ref[i] != 0; };
            std::vector<int32_t> ref_start(n_groups), ref_count(n_groups);
            ParallelChunks(n_groups, ThreadsForWork(partials.size(), nthreads), [&](int glo, int ghi) {
                for (int g = glo; g < ghi; ++g) {
                    int32_t c = 0;
                    for (int p = partial_group_start[g]; p < partial_group_start[g] + partial_group_count[g]; ++p)
                        c += in_reference(partial_group_perm[p]) ? 1 : 0;
                    ref_count[g] = c;
                }
            });
            int n_ref = 0;
            for (int g = 0; g < n_groups; ++g) { ref_start[g] = n_ref; n_ref += ref_count[g]; }
            FillVector<int32_t> scaling_index(n_partials);
            ParallelChunks(n_groups, ThreadsForWork(partials.size(), nthreads), [&](int glo, int ghi) {
                for (int g = glo; g < ghi; ++g) {
                    int32_t q = ref_start[g];
                    for (int p = partial_group_start[g]; p < partial_group_start[g] + partial_group_count[g]; ++p)
                        if (in_reference(partial_group_perm[p])) scaling_index[q++] = partial_group_perm[p];
                }
            });
            const std::vector<int32_t> rest = KeptIndices(n_partials, nthreads, [&](int i) { return !in_reference(i); });
            ParallelChunks(static_cast<int>(rest.size()), ThreadsForWork(rest.size(), nthreads), [&](int lo, int hi) {
                for (int j = lo; j < hi; ++j) scaling_index[n_ref + j] = rest[j];
            });
            FillVector<ScalingRef> scaling_refs(n_partials);
            FillVector<float> scaling_corr(n_partials);
            ParallelChunks(n_partials, partial_threads, [&](int lo, int hi) {
                for (int q = lo; q < hi; ++q) {
                    const PartialObs &o = partials[scaling_index[q]];
                    scaling_refs[q] = {o.frame, o.r->I, o.r->sigma, o.partiality, o.prescaling_corr};
                    scaling_corr[q] = corr_ingested[scaling_index[q]];   // the restore (see the top)
                }
            });

            // The observations a frame's scale is fitted on, frame by frame. Only those the reference
            // is built from (ReferenceWeight's partiality floor): on a fine-sliced sweep half of the
            // partials are rocking-curve tails below it, measured at I/sigma ~ 0.1, and a frame's scale
            // fitted on them is fitted on noise that the reference does not answer to. The Rotation
            // model needs zeta > 0.
            auto fitted_obs = [&](int i) {
                const PartialObs &o = partials[i];
                return partial_group[i] >= 0 && !Unscaled(*o.r) && o.partiality >= min_partiality
                       && std::isfinite(o.r->zeta) && o.r->zeta > 0.0f;
            };
            const int n_fit_frames = static_cast<int>(frame_start.size());
            std::vector<int32_t> fit_start(n_fit_frames + 1, 0);
            ParallelFor(n_fit_frames, nthreads, [&](int f) {
                int32_t n = 0;
                for (int i = frame_start[f]; i < frame_start[f] + frame_count[f]; ++i) n += fitted_obs(i) ? 1 : 0;
                fit_start[f + 1] = n;
            });
            for (int f = 0; f < n_fit_frames; ++f) fit_start[f + 1] += fit_start[f];
            FillVector<ScalingFit> scaling_fit(fit_start.back());
            ParallelFor(n_fit_frames, nthreads, [&](int f) {
                int32_t k = fit_start[f];
                for (int i = frame_start[f]; i < frame_start[f] + frame_count[f]; ++i) {
                    if (!fitted_obs(i)) continue;
                    const PartialObs &o = partials[i];
                    scaling_fit[k++] = {partial_group[i], o.r->I, o.r->sigma, o.partiality, o.prescaling_corr};
                }
            });

            // RunScalingLoop rescales after every iteration before anything reads corr, so the iteration's
            // UpdateCorr is folded into the rescale: the G and the fitted frames as the iteration left
            // them, then the rescale on top - the same two roundings. Nor is that a pass of its own over
            // the copy: the next iteration's group means are the next thing to read corr, so each partial
            // they walk is brought up to date there, in the same walk, and whatever is still owed when the
            // loop stops is applied after it. The partials the means do not walk are read by nothing until
            // the loop is over, so their updates are kept - a few per-frame arrays an iteration - and
            // applied to them once, in order, at the end. Each corr goes through the same updates in the
            // same order.
            CorrUpdate update;
            bool update_owed = false;   // the walked partials have not had `update` yet
            std::vector<CorrUpdate> rest_updates;
            partial_loop = RunScalingLoop("partials", g_partial, frame_count, smooth_window,
                                          [&] {
                ReduceScalingGroupMeans(n_groups, ref_start.data(), ref_count.data(),
                                        scaling_refs, scaling_corr, partial_mean, update_owed ? &update : nullptr);
                update_owed = false;
                FitScalingFrames(scaling_fit, fit_start, MIN_REFLECTIONS, partial_mean, g_partial);
                update.g = g_partial;
                update.fitted = frame_scaled_scratch;
            }, [&](const std::vector<uint8_t> &apply, const std::vector<double> &ratio) {
                update.apply = apply;
                update.ratio = ratio;
                update_owed = true;
                rest_updates.push_back(update);
            });
            if (update_owed)
                ParallelChunks(n_ref, partial_threads, [&](int lo, int hi) {
                    for (int q = lo; q < hi; ++q) update.Apply(scaling_refs[q], scaling_corr[q]);
                });
            ParallelChunks(n_partials - n_ref, partial_threads, [&](int lo, int hi) {
                for (int q = n_ref + lo; q < n_ref + hi; ++q)
                    for (const CorrUpdate &u : rest_updates) u.Apply(scaling_refs[q], scaling_corr[q]);
            });

            // Back into the partials' own order - the order the memo keeps - in the compact array, and
            // from there onto the partials in one sequential pass.
            FillVector<float> memo_corr(n_partials);
            ParallelChunks(n_partials, partial_threads, [&](int lo, int hi) {
                for (int q = lo; q < hi; ++q) memo_corr[scaling_index[q]] = scaling_corr[q];
            });
            ParallelChunks(n_partials, partial_threads, [&](int lo, int hi) {
                for (int i = lo; i < hi; ++i) partials[i].corr = memo_corr[i];
            });
            PartialLoopMemo m{key, partial_loop, frame_scaled_scratch, g_partial, std::move(memo_corr)};
            if (partial_loop_memos.size() == MAX_PARTIAL_LOOP_MEMOS)
                partial_loop_memos.erase(partial_loop_memos.begin());
            partial_loop_memos.push_back(std::move(m));
        }
    }
    const std::vector<uint8_t> partial_scaled = frame_scaled_scratch;
    // The disposition ledger's denominator; the per-frame drops below take frames out of it.
    frame_in_merge.assign(n_frames, 0);
    for (int f = 0; f < n_frames; ++f)
        frame_in_merge[f] = partial_scaled[f] && frame_cell_ok[f] ? 1 : 0;

    // --- 1b. Guard the per-frame partial scales. Unconditional: the smooth-G window below used to be
    //         where this lived, so --smooth-g 0, a dataset with no oscillation width, and every caller
    //         that never sets a smoothing range at all (the viewer among them) had no guard whatsoever.
    {
        std::vector<uint8_t> apply;
        std::vector<double> ratio;
        if (DropCollapsedScales(frame_scaled_scratch, g_partial, apply, ratio)) {
            for (int f = 0; f < n_frames; ++f)
                if (apply[f]) frame_in_merge[f] = 0;
            bool applied_on_gpu = false;
#ifdef JFJOCH_USE_CUDA
            if (gpu_active_) {
                // Same kernel smooth-G uses: multiply the resident corr by a per-frame ratio in place.
                gpu_->SmoothCorr(apply.data(), ratio.data());
                applied_on_gpu = true;
            }
#endif
            if (!applied_on_gpu)
                ParallelChunks(static_cast<int>(partials.size()),
                               ThreadsForWork(partials.size(), nthreads), [&](int lo, int hi) {
                    for (int i = lo; i < hi; ++i) {
                        PartialObs &o = partials[i];
                        if (apply[o.frame] && std::isfinite(o.corr))
                            o.corr = static_cast<float>(o.corr * ratio[o.frame]);
                    }
                });
        }
    }

    // --- 2. G is smoothed across frames (XDS DELPHI-like) inside the scaling loop above. ---

    // Per-frame CC + write G/CC/mosaicity back onto the partials (once). On the GPU the group means +
    // per-frame CC run on the resident (already smoothed) corr; only the tiny per-frame cc/cc_n come back.
    std::vector<double> cc;
    std::vector<int64_t> cc_n;
    bool cc_on_gpu = false;
#ifdef JFJOCH_USE_CUDA
    if (gpu_active_) {
        cc.resize(n_frames);
        cc_n.resize(n_frames);
        gpu_->ComputePartialCC(min_partiality, cc.data(), cc_n.data());
        cc_on_gpu = true;
    }
#endif
    if (!cc_on_gpu) {
        ReducePartialGroupMeans(n_groups, partial_mean);
        ComputePerFrameCC(partial_mean, cc, cc_n);
    }
    last_cc = cc;
    last_cc_n = cc_n;
    last_frame_scaled = partial_scaled;
    if (write_back_per_frame_scale && !light)
        FinalizePerFrameScale(g_partial, cc, cc_n, partial_scaled);

    // The filters below remove observations by zeroing corr, which is what takes an observation out of
    // the 3D combine, the merge and the error model alike (excluding them from the ASU grouping is NOT
    // enough - the combine selects on corr, so their intensity would still reach the fulls). Each is a
    // decision of THIS pass; the restore at the top of the next Run is what undoes it.
    //
    // corr has lived on the device since the scaling loop and it stays there: the filters run as
    // kernels on it, and the restore re-uploads.

    // --- 2a. On the de-novo search pass only, drop observations whose Lorentz geometry is poor. ---
    if (for_search && search_min_zeta > 0.0 && segments.empty()) {   // a full has no rocking geometry
        int64_t n_dropped = 0;
        bool zeta_on_gpu = false;
#ifdef JFJOCH_USE_CUDA
        if (gpu_active_) {
            n_dropped = gpu_->FilterCorrByZeta(search_min_zeta);
            zeta_on_gpu = true;
        }
#endif
        if (!zeta_on_gpu) {
            // One atomic add per chunk, not per observation: the count is an integer sum, so which chunk
            // lands first cannot change it.
            std::atomic<int64_t> dropped = 0;
            ParallelChunks(static_cast<int>(partials.size()), ThreadsForWork(partials.size(), nthreads),
                           [&](int lo, int hi) {
                int64_t n = 0;
                for (int i = lo; i < hi; ++i) {
                    PartialObs &o = partials[i];
                    if (!(std::isfinite(o.r->zeta) && o.r->zeta >= search_min_zeta)) {
                        if (std::isfinite(o.corr) && o.corr > 0.0f) ++n;
                        o.corr = 0.0f;
                    }
                }
                dropped += n;
            });
            n_dropped = dropped;
        }
        if (n_dropped > 0)
            logger->Info("Space-group search: ignoring {} observations with |zeta| < {:.2f} "
                        "(they cross the Ewald sphere near-tangentially and are measured worst)",
                        n_dropped, search_min_zeta);
    }

    // --- 2a'. Search pass only: drop the frames the crystal barely diffracted on, whose 1/G would
    //          amplify their intensities into a P1 merge with no multiplicity to catch them. ---
    if (for_search) {
        std::vector<int64_t> n_obs(n_frames, 0);
        for (int f = 0; f < n_frames; ++f)
            if (frame_scaled_scratch[f] && std::isfinite(g_partial[f]) && g_partial[f] > 0.0)
                n_obs[f] = frame_count[f];
        if (std::any_of(n_obs.begin(), n_obs.end(), [](int64_t c) { return c > 0; })) {
            // Against the precision-weighted typical frame - see MeasureSweepQuality.
            const double floor_g = TypicalFrameScale(g_partial, n_obs) * SEARCH_MIN_SCALE_RATIO;
            std::vector<uint8_t> reject(n_frames, 0);
            int n_rejected = 0;
            for (int f = 0; f < n_frames; ++f)
                if (frame_scaled_scratch[f] && std::isfinite(g_partial[f]) && g_partial[f] > 0.0
                    && g_partial[f] < floor_g) {
                    reject[f] = 1;
                    ++n_rejected;
                }
            if (n_rejected > 0) {
                bool reject_on_gpu = false;
#ifdef JFJOCH_USE_CUDA
                if (gpu_active_) {
                    gpu_->FilterCorrByFrame(reject.data());
                    reject_on_gpu = true;
                }
#endif
                if (!reject_on_gpu)
                    ParallelChunks(static_cast<int>(partials.size()),
                                   ThreadsForWork(partials.size(), nthreads), [&](int lo, int hi) {
                        for (int i = lo; i < hi; ++i)
                            if (reject[partials[i].frame]) partials[i].corr = 0.0f;
                    });
                logger->Info("Space-group search: ignoring {} of {} frames whose scale came out below "
                            "1/{:.0f} of the run's typical frame (the crystal barely diffracted there)",
                            n_rejected, n_frames, 1.0 / SEARCH_MIN_SCALE_RATIO);
            }
        }
    }

    // --- 2b. Drop frames that do not agree with the merged reference (--min-image-cc). ---
    if (min_cc_for_image > 0.0) {
        std::vector<uint8_t> reject(n_frames, 0);
        int n_rejected = 0;
        for (int f = 0; f < n_frames; ++f)
            if (std::isfinite(cc[f]) && cc_n[f] >= MIN_REFLECTIONS_FOR_IMAGE_CC && cc[f] < min_cc_for_image) {
                reject[f] = 1;
                ++n_rejected;
            }
        if (n_rejected > 0) {
            for (int f = 0; f < n_frames; ++f)
                if (reject[f]) frame_in_merge[f] = 0;
            bool reject_on_gpu = false;
#ifdef JFJOCH_USE_CUDA
            if (gpu_active_) {
                gpu_->FilterCorrByFrame(reject.data());
                reject_on_gpu = true;
            }
#endif
            if (!reject_on_gpu)
                ParallelChunks(static_cast<int>(partials.size()),
                               ThreadsForWork(partials.size(), nthreads), [&](int lo, int hi) {
                    for (int i = lo; i < hi; ++i)
                        if (reject[partials[i].frame]) partials[i].corr = 0.0f;
                });
            logger->Info("Rejected {} of {} frames correlating below {:.2f} with the merged reference",
                        n_rejected, n_frames, min_cc_for_image);
        }
    }

    section_mark.Stop();
    TimingMark combine_mark(*logger, "rsm combine and scale fulls");
    // --- 3. 3D combine of per-frame partials into fulls (fulls inherit their ASU group here). ---
    bool fulls_csr_built = false;
    bool combined_on_gpu = false;
    bool scaled_fulls_on_gpu = false;
    ScalingLoopOutcome fulls_loop;
#ifdef JFJOCH_USE_CUDA
    // GPU combine (+ scale-fulls) keeps the fulls resident on the device: combine, then build the frame /
    // ASU-group CSRs on the host from just the small key arrays (a deterministic counting sort - no GPU
    // stable-sort), scale the fulls in place, and download only once. Mirrors Combine() + the Unity
    // scale-fulls loop below. Only the diagnostic dump (serial, one writer) falls back to CPU. The
    // decay/absorption correction surfaces run on the downloaded fulls (px/py is carried through the
    // combine) and their corrected corr is re-uploaded before the resident merge - so they stay on the GPU.
    if (gpu_active_ && !observation_dump) {
        // The smoothed corr is already resident (scaling + smooth-G ran on the device, no round-trip).
        const int nf = gpu_->Combine(rawrun_group.data(), min_partiality, capture_uncertainty_coeff,
                                     min_captured_fraction, max_frame_gap, fulls_dropped_overloaded);
        g_full.assign(n_frames, 1.0);

        if (scale_fulls && nf > 0) {
            // Frame + group CSRs over the emit-ordered fulls, built on the device by stable sorts: each
            // frame's and each group's fulls in index order. frame is always in [0, n_frames); group is <0
            // for absent/out-of-range fulls, which no group lists.
            std::vector<int32_t> f_count(n_frames);
            gpu_->BuildFullsCSRs(f_count.data(), fulls_group_start, fulls_group_perm);
            fulls_csr_built = true;

            gpu_->ResetFullsScale();
            if (static_cast<int>(g_full.size()) != n_frames) g_full.assign(n_frames, 1.0);
            std::vector<double> g_fit(n_frames), info(n_frames);
            std::vector<uint8_t> scaled_dev(n_frames);
            fulls_loop = RunFullsScalingLoop(g_full, g_fit, f_count, [&] {
                gpu_->FitFullsScale(min_partiality);
                gpu_->GetG(g_fit.data(), scaled_dev.data());
                gpu_->GetInfo(info.data());
                frame_scaled_scratch = scaled_dev;
                frame_info_scratch = info;
            }, [&](const std::vector<uint8_t> &apply, const std::vector<double> &ratio) {
                gpu_->SmoothFullsCorr(apply.data(), ratio.data());
            });
            scaled_fulls_on_gpu = true;
        }

        // resize, not assign: the gather below writes every field of every full, so zeroing 80 bytes
        // each first is a few hundred megabytes of pure write traffic per chain. The staging arrays are
        // members for the same reason. Nothing in them survives the gather either, so when they have
        // to grow they are freed first: growing in place would copy the previous chain's records into
        // the new allocation only for the gather to overwrite them.
        if (static_cast<size_t>(nf) > fulls.capacity()) {
            Free(fulls);
            fulls_staging = {};
        }
        fulls.resize(nf);
        FullsStaging &st = fulls_staging;
        st.Resize(nf);
        gpu_->GetFulls(st.run.data(), st.I.data(), st.sigma.data(), st.d.data(),
                       st.image_number.data(), st.frame.data(), st.unscaled.data(), st.clipped.data(),
                       st.group.data());
        gpu_->GetFullsPeak(st.peak.data());
        const ObsPosition &pos = *obs_position;
        gpu_->GetFullsVariance(st.var_bkg.data(), st.var_per_I.data(), st.capture.data());
        if (scaled_fulls_on_gpu) gpu_->GetFullsCorr(st.corr.data());
        gpu_->FullsDownloaded();
        ParallelChunks(nf, ThreadsForWork(nf, nthreads), [&](int lo, int hi) {
            for (int i = lo; i < hi; ++i) {
                Obs &o = fulls[i];
                o.h = rawrun_h[st.run[i]]; o.k = rawrun_k[st.run[i]]; o.l = rawrun_l[st.run[i]];
                o.I = st.I[i]; o.sigma = st.sigma[i]; o.d = st.d[i];
                o.var_bkg = st.var_bkg[i]; o.var_per_I = st.var_per_I[i]; o.capture = st.capture[i];
                o.prescaling_corr = 1.0f; o.partiality = 1.0f;
                o.corr = scaled_fulls_on_gpu ? st.corr[i] : 1.0f;
                o.image_number = st.image_number[i]; o.frame = st.frame[i];
                o.px = pos.px[st.peak[i]]; o.py = pos.py[st.peak[i]];
                o.unscaled = st.unscaled[i]; o.clipped = st.clipped[i]; o.group = st.group[i];
                // A full has no rocking geometry of its own and carries no background; the combine on
                // the device does not produce these, and a reused buffer would keep the last chain's.
                o.zeta = 0.0f; o.delta_phi = 0.0f; o.bkg = 0.0f;
            }
        });
        logger->Info("3D combine{} (GPU): {} fulls, {} rocking events dropped for a saturated pixel",
                    scaled_fulls_on_gpu ? " + scale-fulls" : "", nf, fulls_dropped_overloaded);
        combined_on_gpu = true;
    }
    fulls_on_device_ = combined_on_gpu;
    // The CPU combine is the one host stage left that reads corr off the partials, and it only runs for
    // the diagnostic observation dump - so the scatter across the fat struct happens here, where it is
    // wanted, instead of on every pass.
    if (gpu_active_ && !combined_on_gpu) {
        std::vector<float> corr(partials.size());
        gpu_->GetCorr(corr.data());
        ParallelChunks(static_cast<int>(partials.size()), ThreadsForWork(partials.size(), nthreads),
                       [&](int lo, int hi) {
            for (int i = lo; i < hi; ++i) partials[i].corr = corr[i];
        });
    }
#endif
    if (!combined_on_gpu)
        Combine();
    if (!fulls_csr_built)
        BuildFullsGroupCSR(n_groups);

    // --- 4. Scale the fulls (XDS order, Unity model). ---
    // On the fulls the host combined: the per-frame CSR this loop slices is built by Combine(). Fulls
    // combined on the GPU were scaled there - unless there were none, and then there is nothing to scale.
    if (scale_fulls && !combined_on_gpu) {
        // On a working copy of the fulls, as the partials' loop (ScalingRef and ScalingFit in the header):
        // full_index[q] is the full at position q, in the group CSR's order and then the fulls in no group.
        const int nf = static_cast<int>(fulls.size());
        const size_t full_threads = ThreadsForWork(fulls.size(), nthreads);
        const int nf_grouped = static_cast<int>(fulls_group_perm.size());
        const std::vector<int32_t> ungrouped = KeptIndices(nf, nthreads, [&](int i) { return fulls[i].group < 0; });
        FillVector<int32_t> full_index(nf);
        ParallelChunks(nf, full_threads, [&](int lo, int hi) {
            for (int q = lo; q < hi; ++q)
                full_index[q] = q < nf_grouped ? fulls_group_perm[q] : ungrouped[q - nf_grouped];
        });
        FillVector<ScalingRef> full_refs(nf);
        FillVector<float> full_corr(nf);
        ParallelChunks(nf, full_threads, [&](int lo, int hi) {
            for (int q = lo; q < hi; ++q) {
                const Obs &o = fulls[full_index[q]];
                full_refs[q] = {o.frame, o.I, o.sigma, o.partiality, o.prescaling_corr};
                full_corr[q] = o.corr;
            }
        });
        std::vector<int32_t> full_group_count(n_groups);
        for (int g = 0; g < n_groups; ++g)
            full_group_count[g] = fulls_group_start[g + 1] - fulls_group_start[g];
        // The partials' filters for the Unity model, which needs no zeta, and whose coefficient is the
        // mean itself: the partiality is folded into the full, and prescaling_corr is 1.
        auto fitted_full = [&](const Obs &o) {
            return o.group >= 0 && !o.unscaled && o.partiality >= min_partiality;
        };
        std::vector<int32_t> fit_start(n_frames + 1, 0);
        ParallelFor(n_frames, nthreads, [&](int f) {
            int32_t n = 0;
            for (int p = fulls_frame_start[f]; p < fulls_frame_start[f] + fulls_frame_count[f]; ++p)
                n += fitted_full(fulls[fulls_frame_perm[p]]) ? 1 : 0;
            fit_start[f + 1] = n;
        });
        for (int f = 0; f < n_frames; ++f) fit_start[f + 1] += fit_start[f];
        FillVector<ScalingFit> full_fit(fit_start.back());
        ParallelFor(n_frames, nthreads, [&](int f) {
            int32_t k = fit_start[f];
            for (int p = fulls_frame_start[f]; p < fulls_frame_start[f] + fulls_frame_count[f]; ++p) {
                const Obs &o = fulls[fulls_frame_perm[p]];
                if (!fitted_full(o)) continue;
                full_fit[k++] = {o.group, o.I, o.sigma, 1.0f, 1.0f};
            }
        });

        std::vector<double> full_mean, g_fit(n_frames);
        fulls_loop = RunFullsScalingLoop(g_full, g_fit, fulls_frame_count, [&] {
            ReduceScalingGroupMeans(n_groups, fulls_group_start.data(), full_group_count.data(), full_refs,
                                    full_corr, full_mean);
            FitScalingFrames(full_fit, fit_start, 1, full_mean, g_fit);
        }, [&](const std::vector<uint8_t> &apply, const std::vector<double> &ratio) {
            ParallelChunks(nf, full_threads, [&](int lo, int hi) {
                for (int q = lo; q < hi; ++q) {
                    float &corr = full_corr[q];
                    const int f = full_refs[q].frame;
                    if (apply[f] && std::isfinite(corr))
                        corr = static_cast<float>(corr * ratio[f]);
                }
            });
        });
        ParallelChunks(nf, full_threads, [&](int lo, int hi) {
            for (int q = lo; q < hi; ++q) fulls[full_index[q]].corr = full_corr[q];
        });
        logger->Info("Scaled fulls (XDS order, Unity model)");
    }
    // The total scale each frame's fulls were amplified by - partial scale, incident flux and the fulls'
    // own G (corr = 1/G here) - taken BEFORE the correction surfaces fold per-observation terms into
    // corr, and before a collapsed frame's fulls are zeroed (a zeroed corr says nothing about the
    // frame's scale). Read by MergeAndStats for the CC1/2 weight.
    frame_scale_fulls.assign(n_frames, NAN);
    for (const auto &o : fulls)
        if (std::isfinite(o.corr) && o.corr > 0.0f && !std::isfinite(frame_scale_fulls[o.frame])) {
            const double gp = g_partial[o.frame] * frame_flux[o.frame];
            frame_scale_fulls[o.frame] = (std::isfinite(gp) && gp > 0.0 ? gp : 1.0) / o.corr;
        }
    const bool rejected_full_scales =
            scale_fulls && DropCollapsedFullScales(combined_on_gpu && scaled_fulls_on_gpu);
#ifdef JFJOCH_USE_CUDA
    // The host fulls' corr is the truth from here on; a merge on the resident (GPU) fulls reads the
    // device copy, so every change to it is pushed back before the next device merge.
    auto upload_fulls_corr = [&]() {
        TimingMark upload_mark(*logger, "rsm/w corr upload");
        std::vector<float> fcorr(fulls.size());
        ParallelChunks(static_cast<int>(fulls.size()), ThreadsForWork(fulls.size(), nthreads),
                       [&](int lo, int hi) {
            for (int i = lo; i < hi; ++i) fcorr[i] = fulls[i].corr;
        });
        gpu_->SetFullsCorr(fcorr.data());
    };
    // Right away, not with the corrections below: the merge just before the surfaces must see the
    // collapsed frames' fulls gone on the device exactly as the host merge does.
    if (rejected_full_scales && combined_on_gpu && scaled_fulls_on_gpu)
        upload_fulls_corr();
#endif

    combine_mark.Stop();
    TimingMark surfaces_mark(*logger, "rsm correction surfaces and frame disposition");
    // --- 4b. Optional correction surfaces (decay = resolution x time; absorption = goniometer-frame
    //         diffracted-beam direction), each an alternating multiplicative fit of the fulls' corr against
    //         the merged reference. Cheap host loops over the downloaded fulls; applied only on the final
    //         in-symmetry merge, never the P1 space-group search pass (corrections there add risk and can
    //         perturb the symmetry determination) and never on a merge that is not an output: a surface
    //         is a correction to the merged INTENSITIES, and a pass whose intensities are thrown away has
    //         nowhere to put one - the fitted gain lives on the fulls, which the next pass rebuilds. ---
    const bool refine_surfaces = !for_search && full_stats && !light;
    // What runs along the frames of ONE sweep - the damage monitor, the sweep ledger, the per-batch B and
    // the surfaces, each read in one goniometer and one detector setting - has no meaning across the
    // segments of several, and is left out there. The decay is fitted along the dose order instead.
    const bool along_frames = segments.empty();
    const bool corrections =
        refine_surfaces && (refine_decay_b || absorption_iter > 0
                            || (along_frames && (modulation_iter > 0 || relative_b_deg > 0.0)));
    segment_results.assign(segments.size(), Result::Segment{});
    segment_decay_model.clear();
    // Radiation-damage monitor: measure the per-batch relative-B on the scaled fulls BEFORE any correction
    // (report-only; captures the full damage signature, not a residual). Skipped on the P1 search pass.
    std::unique_ptr<TimingMark> sub_mark;
    auto sub = [&](const char *n) { sub_mark.reset(); sub_mark = std::make_unique<TimingMark>(*logger, std::string("rsm/s ") + n); };
    sub("damage B");
    if (refine_surfaces && along_frames)
        MeasureRadiationDamageB(n_groups);
    // Sweep-quality diagnostic, on the per-frame scale the partial scaling just fitted (the flux is
    // already out of it) and the per-frame CC computed above. It drops nothing itself; the ranges it
    // segments are the ledger 4c below decides on.
    sub("sweep quality");
    if (refine_surfaces && along_frames)
        MeasureSweepQuality(partial_scaled, cc, cc_n);
    // CC1/2 of these same fulls with the surfaces not yet folded in, for the caller's cross-pass quality
    // guard: the pass this one is judged against fits no surfaces of its own, so it is the uncorrected
    // number on both sides or the two are not the same measurement. It takes the whole merge to produce:
    // CC1/2 is read off the half-set means, which are inverse-variance sums over the error model's
    // sigmas, and the reflections it is taken over are the ones the resolution cutoff kept - so the
    // half-set accumulate on its own would be a different quantity, not a cheaper form of this one. The
    // merged intensities are thrown away here (full_stats false, as on a pass that writes nothing), which
    // leaves the parts that only fill in an output file out of the bill. A merge is too much to spend on
    // a number nobody asked for, hence the opt-in.
    std::optional<double> cc_half_before_corrections;
    if (measure_cc_before_corrections && corrections) {
        cc_half_before_corrections = MergeAndStats(n_groups, for_search,
                                                   combined_on_gpu && scaled_fulls_on_gpu,
                                                   /*full_stats=*/false).statistics.overall.cc_half_internal;
        logger->Info("CC1/2 before the correction surfaces: {:.4f} (the merge just above; the pass this "
                    "one is judged against fits no surfaces, so this is what the two are compared on)",
                    *cc_half_before_corrections);
    }
    auto set_fulls_corr = [&](const std::vector<float> &c) {
        TimingMark walk_mark(*logger, "rsm/w corr walk");
        ParallelChunks(static_cast<int>(fulls.size()), ThreadsForWork(fulls.size(), nthreads), [&](int lo, int hi) {
            for (int i = lo; i < hi; ++i) fulls[i].corr = c[i];
        });
    };
    std::vector<float> corr_before_decay = refine_surfaces ? FullsCorr() : std::vector<float>{};
    auto fit_surfaces = [&]() {
        // The three surfaces overlap, so the one fitted first gets the first claim and the others are tested
        // on what it left - the order decides what is adopted. Detector first: every frame of the sweep
        // measures the static detector pattern, so its fine grid is the best-determined of the three. Then
        // the time x detector surface, which takes what changes through the sweep. The goniometer-frame
        // surface last: its cells collect directions from the whole sweep and the whole resolution range,
        // so fitted first it soaks up part of both others and fits it where it is not. Measured with the gate
        // below: goniometer frame first, a 5 keV sweep then refused the time surface and fell from ISa 31.8
        // to 20.1 (R_meas 7.8 -> 8.9%, CC to the model 0.8307 -> 0.8282), and a finely sliced sweep with a
        // large drift went from R_meas 18.2 to 19.6%; time surface first, the detector surface was refused
        // after it on a 16 keV sweep that it takes from ISa 33 to 40. In this order neither happens.
        // The two crystal-frame candidates come last, the smooth spherical-harmonic one before the grid:
        // the grid is then tested on what the smooth surface left, and where that surface is refused the
        // grid sees exactly what it saw before.
        sub("modulation");
        if (refine_surfaces && along_frames && modulation_iter > 0)
            RefineModulation(modulation_iter, n_groups);
        sub("absorption time");
        if (refine_surfaces && along_frames && absorption_iter > 0)
            RefineAbsorptionTime(absorption_iter, n_groups);
        sub("absorption SH");
        if (refine_surfaces && along_frames && absorption_iter > 0)
            RefineAbsorptionSH(absorption_iter, n_groups);
        sub("absorption gonio");
        if (refine_surfaces && along_frames && absorption_iter > 0)
            RefineAbsorption(absorption_iter, n_groups);
        sub("absorption joint");
        if (refine_surfaces && !along_frames && absorption_iter > 0)
            RefineAbsorptionJoint(absorption_iter, n_groups);
    };
    // The outlier flags of the merge of the chain without the decay where that chain was kept, on a single
    // sweep (see the outlier test below); empty otherwise.
    std::vector<uint8_t> decay_merge_rejected;
    // The decay, the relative B and the surfaces, each fitted on what the corr of the fulls holds now
    // (corr_before_decay).
    auto fit_corrections = [&]() {
        decay_merge_rejected.clear();
        // The decay and the relative B are fitted on the host, on a copy of the corr, beside the surfaces
        // fitted without them on the fulls' own (on the device where there is one): neither reads what the
        // other writes. Where no decay is applied that surface chain is the whole answer; where one is, it
        // is the chain the decay is judged against below.
        std::vector<float> corr_decay = corr_before_decay;
        bool decay_applied = false;
        std::future<void> decay;
        if (refine_surfaces && (refine_decay_b || (along_frames && relative_b_deg > 0.0)))
            decay = std::async(std::launch::async, [&] {
                TimingMark decay_mark(*logger, "rsm/s decay");
                if (refine_decay_b)
                    decay_applied = RefineDecay(n_groups, corr_decay);
                decay_mark.Stop();
                TimingMark relative_b_mark(*logger, "rsm/s relative B");
                if (along_frames && relative_b_deg > 0.0)   // per-batch relative-B on top of the single decay slope
                    decay_applied = RefineRelativeB(n_groups, corr_decay) || decay_applied;
            });
        fit_surfaces();
        sub("decay wait");
        if (decay.valid())
            decay.get();
        decay_terms_kept = {};
        decay_terms_kept_valid = false;
        // The decay and the relative B take the first claim on a resolution x time trend, and the time x
        // detector surface after them can take only what they left - though it models a trend that is not
        // linear in dose better than the single slope does. Both chains are cheap next to the pass, so where
        // the decay was adopted the surfaces are fitted a second time on top of it and the merge decides: the
        // chain whose merged CC1/2, per shell on Fisher's z, is higher is kept. The chain with the decay is
        // fitted and scored last: it is kept more often than not, and its merge is then the last one made,
        // which the final merge takes up (MergeCoreReusable).
        if (decay_applied) {
            // MergeAndStats reads the corr and writes none of it back, so nothing needs restoring after it.
            auto chain_score = [&]() {
                sub("decay chain score");
#ifdef JFJOCH_USE_CUDA
                if (combined_on_gpu && scaled_fulls_on_gpu)
                    upload_fulls_corr();
#endif
                const auto m = MergeAndStats(n_groups, for_search, combined_on_gpu && scaled_fulls_on_gpu,
                                             /*full_stats=*/false).statistics;
                double z = 0.0;
                int n = 0;
                for (const auto &sh : m.shells)
                    if (std::isfinite(sh.cc_half) && std::fabs(sh.cc_half) < 1.0) { z += std::atanh(sh.cc_half); ++n; }
                return n > 0 ? z / n : std::atanh(std::clamp(m.overall.cc_half, -0.999999, 0.999999));
            };
            const double z_without = chain_score();
            const std::vector<float> corr_without = FullsCorr();
            const std::vector<uint8_t> rejected_without = merge_rejected;
            set_fulls_corr(corr_decay);
            fit_surfaces();
            const double z_with = chain_score();
            const bool keep_decay = z_with > z_without;
            ++run_counts.decay_judged;
            run_counts.decay_kept += keep_decay ? 1 : 0;
            if (!keep_decay) {
                set_fulls_corr(corr_without);
                segment_decay_model = "none";
                // Not with several sweeps: the resolution scale below changes their corr after the choice.
                if (along_frames)
                    decay_merge_rejected = rejected_without;
            }
            logger->Info("Decay against the surfaces alone: merged CC1/2 per shell on Fisher's z {:+.4f} with the "
                        "decay, {:+.4f} without => {}", z_with, z_without,
                        keep_decay ? "decay kept" : "decay dropped, the surfaces fitted without it kept");
        }
        // What the decay and the surfaces leave between the sweeps, shell by shell. After the choice above and
        // not inside it: a sweep's scale error is shared by both half-sets, so it raises CC1/2 rather than
        // lowers it, and that comparison takes the side of leaving it in (measured: fitted inside the decay, it was
        // dropped with it on a multi-sweep set where it more than halved its own held-out residual).
        if (refine_surfaces && refine_decay_b && !along_frames)
            if (const int nb = RefineSegmentResolutionScale(n_groups); nb > 0)
                segment_decay_model += nb == 1 ? std::string(" + resolution scale per sweep")
                                               : fmt::format(" + resolution scale per sweep in {} blocks of frames", nb);
    };
    fit_corrections();
    // The corrections above were fitted on every observation, the merge's outliers among them - a powder
    // ring over part of the sweep, a zinger - and the fits weigh an observation by how strong it is,
    // not by how well it agrees: a few thousand ring observations took the decay slope to its clamp and
    // had the time x detector and crystal-frame surfaces refused, leaving the whole sweep uncorrected.
    // So the merge's outlier tests are run on the corrected fulls, the observations they reject leave
    // the fulls for good (as XDS's MISFITs leave its data), and every correction is fitted once more,
    // from the uncorrected fulls, on what remains. For good, not only out of the fits: the final merge,
    // at the refitted corrections, accepts a tenth to a quarter of them again, and let back in on that
    // test they cost ISa and R-free on a sweep with a powder ring - a reflection measured mostly under
    // the ring has a ring value for its median, and the test cannot see them there.
    // That merge is often made already: where the last merge of the corrections read the corr the fulls have
    // now (the chain with the decay, kept), or the chain without it was kept on a single sweep, whose flags
    // were taken. A merge starts from the fulls and nothing an earlier merge left (its error model from
    // a = 1, b = 0), so those flags stand and the merge is not made again.
    sub("outlier merge");
    size_t rejected_before_refit = 0;
    if (corrections && reject_outliers) {
        if (!decay_merge_rejected.empty() || MergeCoreReusable(for_search, combined_on_gpu && scaled_fulls_on_gpu))
            ++run_counts.merge_reuses;
        else {
#ifdef JFJOCH_USE_CUDA
            if (combined_on_gpu && scaled_fulls_on_gpu)
                upload_fulls_corr();
#endif
            MergeAndStats(n_groups, for_search, combined_on_gpu && scaled_fulls_on_gpu, /*full_stats=*/false);
        }
        const std::vector<uint8_t> &rejected = decay_merge_rejected.empty() ? merge_rejected : decay_merge_rejected;
        for (size_t i = 0; i < fulls.size(); ++i)
            if (rejected[i] && corr_before_decay[i] > 0.0f) { corr_before_decay[i] = 0.0f; ++rejected_before_refit; }
        if (rejected_before_refit == 0)
            logger->Info("Corrections not refitted: the merge rejects no observation as an outlier");
        else {
            logger->Info("Corrections refitted without the {} observations the merge rejects as outliers",
                        rejected_before_refit);
            set_fulls_corr(corr_before_decay);
            segment_decay_model.clear();
            fit_corrections();
        }
    }
    sub("disposition");

    // --- 4c. The disposition. What keeping each batch of the sweep costs the merged intensities
    //         (delta-CC1/2), which frames cost too much, and what became of every frame of the run.
    //         LAST, on the corrected fulls: a trend the corrections have already removed must not be
    //         rejected a second time as if it were still there. Taking a frame's observations out is
    //         zeroing their corr, the same mechanism every other filter of this pass uses. ---
    bool rejected_frames = false;
    if (refine_surfaces && sweep_quality.measured) {
        MeasureBatchDeltaCCHalf(n_groups);
        for (int f = 0; f < n_frames; ++f)
            rejected_frames = rejected_frames || frame_rejected[f];
        if (rejected_frames)
            ParallelChunks(static_cast<int>(fulls.size()), ThreadsForWork(fulls.size(), nthreads), [&](int lo, int hi) {
                for (int i = lo; i < hi; ++i)
                    if (frame_rejected[fulls[i].frame]) fulls[i].corr = 0.0f;
            });
        CountSweepDisposition();
    }
#ifdef JFJOCH_USE_CUDA
    // The corrections and the frame rejection mutate the host fulls' corr; push it to the device so the
    // merge reads it. (The collapsed-scale drop was pushed where it happened.)
    if ((corrections || rejected_frames) && combined_on_gpu && scaled_fulls_on_gpu)
        upload_fulls_corr();
    if (gpu_active_)
        gpu_->SurfaceRelease();
#endif

    sub_mark.reset();
    surfaces_mark.Stop();
    // --- 5. Error model + merge + statistics. ---
    TimingMark merge_mark(*logger, "rsm merge and statistics");
    // Where the last merge of the corrections was made on exactly this corr - the chain kept above, with
    // no observation or frame rejected since - it is this merge up to its outputs, and only those are made.
    const bool resident = combined_on_gpu && scaled_fulls_on_gpu;
    const bool reuse_core = MergeCoreReusable(for_search, resident);
    if (reuse_core) {
        ++run_counts.merge_reuses;
        logger->Debug("Final merge: the last merge of the corrections was on the same corr, its outputs made from it");
    }
    auto r = reuse_core ? MergeOutputs(n_groups, full_stats) : MergeAndStats(n_groups, for_search, resident, full_stats);
    merge_mark.Stop();
    r.statistics.n_observations_rejected_before_refit = rejected_before_refit;
    // A frame is in the merge as the disposition ledger counts it (CountSweepDisposition); where the ledger
    // did not run, as the per-frame guards left it.
    const auto &disposition = r.statistics.sweep_quality.frame_disposition;
    r.statistics.image_merged.assign(n_frames, 0);
    for (int f = 0; f < n_frames; ++f)
        r.statistics.image_merged[f] = disposition.empty()
                                       ? frame_in_merge[f]
                                       : disposition[f] != static_cast<uint8_t>(FrameDisposition::Rejected);
    r.scaling_iterations_partials = partial_loop.iterations;
    r.scaling_iterations_fulls = fulls_loop.iterations;
    r.scaling_converged = partial_loop.converged && (fulls_loop.iterations == 0 || fulls_loop.converged);
    // With the surfaces off (or none of them adopted) the merge that just ran IS the uncorrected one, so
    // its CC1/2 is the answer without a second merge. A caller that did not ask keeps the NaN.
    if (measure_cc_before_corrections)
        r.cc_half_before_corrections = cc_half_before_corrections.value_or(r.statistics.overall.cc_half_internal);
    // Each segment's scale: the median of its frames' scales, at the run's gauge.
    for (size_t k = 0; k < segments.size(); ++k) {
        std::vector<double> g;
        for (int32_t f = segments[k].first_frame; f < segments[k].first_frame + segments[k].n_frames; ++f)
            if (fulls_frame_count[f] > 0 && std::isfinite(g_full[f]) && g_full[f] > 0.0)
                g.push_back(g_full[f]);
        if (!g.empty())
            segment_results[k].scale = median_of(g);
    }
    r.segments = segment_results;
    r.segment_decay_model = segment_decay_model;
    // The fulls and the merge's working arrays are rebuilt by every arm before they are read, so they go
    // with it: kept, they sat beside the next arm's combine and through everything the caller did between
    // merges - on a large cell in P1, the fulls and about 330 bytes per ASU group, gigabytes. Faulting them
    // in again costs each arm a fraction of a second.
    logger->Debug("TIMING rsm/w surface rounds {:.3f}", run_counts.round_seconds);
    logger->Debug("Run counts: {} surface fits, {} rounds; {} merges made, {} taken from a merge already made; "
                  "decay judged against the surfaces {} time(s), kept {}", run_counts.surface_calls,
                  run_counts.surface_rounds, run_counts.merges, run_counts.merge_reuses, run_counts.decay_judged,
                  run_counts.decay_kept);
    ReleaseMergeScratch();
    Free(fulls);
    Free(fulls_staging);
    Free(fulls_group_start);
    Free(fulls_group_perm);
    return r;
}
