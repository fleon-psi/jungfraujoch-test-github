// SPDX-FileCopyrightText: 2026 Filip Leonarski, Paul Scherrer Institute <filip.leonarski@psi.ch>
// SPDX-License-Identifier: GPL-3.0-only

#include <catch2/catch_all.hpp>

#include <cmath>
#include <algorithm>
#include <map>
#include <random>

#include "../rugnux/Rugnux.h"
#include "../rugnux/RugnuxJointSweeps.h"
#include "../image_analysis/scale_merge/RotationScaleMerge.h"
#include "../image_analysis/scale_merge/CrystalSetting.h"
#include "../image_analysis/scale_merge/ReindexAmbiguity.h"
#include "../image_analysis/bragg_prediction/BraggPrediction.h"
#include "../common/JFJochMath.h"

namespace {

// A tetragonal P4 crystal: Laue class 4/m on a 4/mmm lattice, so (k, h, -l) indexes it a second way.
const gemmi::SpaceGroup &P4() { return *gemmi::find_spacegroup_by_name("P 4"); }
constexpr float A = 60.0f, C = 40.0f;

std::array<int, 3> P4Key(int h, int k, int l) {
    // the 4/m ASU representative, enough to give equivalents one intensity
    std::array<int, 3> best{h, k, l};
    const std::array<std::array<int, 3>, 8> eq{{{h, k, l}, {-k, h, l}, {-h, -k, l}, {k, -h, l},
                                                {-h, -k, -l}, {k, -h, -l}, {h, k, -l}, {-k, h, -l}}};
    for (const auto &e: eq) best = std::max(best, e);
    return best;
}

// Four observations of every reflection, with counting noise of `sigma`.
JointMemberSweep MakeSweep(const std::map<std::array<int, 3>, double> &truth, const gemmi::Op &indexed_as,
                           int n_frames, uint32_t seed, double sigma = 10.0) {
    std::mt19937 rng(seed);
    std::normal_distribution<double> noise(0.0, sigma);
    JointMemberSweep s;
    s.n_frames = n_frames;
    s.cell = UnitCell{A, A, C, 90, 90, 90};
    s.space_group = P4();
    s.isa = 1000.0 / sigma;   // what its error model would resolve: the noise level against the intensities
    for (const auto &[hkl, I]: truth) {
        const auto m = indexed_as.apply_to_hkl({{hkl[0], hkl[1], hkl[2]}});
        const auto d = static_cast<float>(1.0 / std::sqrt((hkl[0] * hkl[0] + hkl[1] * hkl[1]) / (A * A)
                                                          + hkl[2] * hkl[2] / (C * C)));
        double sum = 0;
        for (int i = 0; i < 4; ++i) {
            ScaledFull f;
            f.h = m[0]; f.k = m[1]; f.l = m[2];
            f.I = static_cast<float>(I + noise(rng));
            f.sigma = static_cast<float>(sigma);
            f.image_number = static_cast<float>(rng() % n_frames);
            f.var_bkg = 4.0f;
            f.var_per_I = 0.5f;
            f.capture = 0.0f;
            f.d = d;
            s.fulls.push_back(f);
            sum += f.I;
        }
        MergedReflection r;
        r.h = m[0]; r.k = m[1]; r.l = m[2];
        r.I = static_cast<float>(sum / 4);
        r.sigma = static_cast<float>(sigma / 2);
        r.I_half[0] = (s.fulls[s.fulls.size() - 4].I + s.fulls[s.fulls.size() - 2].I) / 2;
        r.I_half[1] = (s.fulls[s.fulls.size() - 3].I + s.fulls[s.fulls.size() - 1].I) / 2;
        r.d = d;
        s.merged.push_back(r);
    }
    s.d_min = s.merged.empty() ? NAN : std::min_element(s.merged.begin(), s.merged.end(), [](const auto &a, const auto &b) {
        return a.d < b.d;
    })->d;
    return s;
}

// The reflections of `truth` finer than `d` dropped: a sweep that stops there.
std::map<std::array<int, 3>, double> CoarserThan(const std::map<std::array<int, 3>, double> &truth, double d) {
    std::map<std::array<int, 3>, double> t;
    for (const auto &[hkl, I]: truth)
        if (1.0 / std::sqrt((hkl[0] * hkl[0] + hkl[1] * hkl[1]) / (A * A) + hkl[2] * hkl[2] / (C * C)) >= d)
            t[hkl] = I;
    return t;
}

std::map<std::array<int, 3>, double> Truth(uint32_t seed) {
    std::mt19937 rng(seed);
    std::exponential_distribution<double> wilson(1.0);
    std::map<std::array<int, 3>, double> t;
    for (int h = -12; h <= 12; ++h)
        for (int k = -12; k <= 12; ++k)
            for (int l = -8; l <= 8; ++l) {
                if (!(h || k || l)) continue;
                const auto key = P4Key(h, k, l);
                if (!t.contains(key)) t[key] = 1000.0 * wilson(rng);
            }
    return t;
}

}  // namespace

TEST_CASE("RelateJointSweeps_AmbiguityRecoveredAndAStrangerLeftOut", "[Rugnux]") {
    const auto truth = Truth(1);
    const gemmi::Op twin = gemmi::parse_triplet("y,x,-z");   // h,k,l -> k,h,-l
    std::vector<JointMemberSweep> sweeps;
    sweeps.push_back(MakeSweep(truth, gemmi::Op::identity(), 100, 2, 10.0));   // the reference: the best measured
    sweeps.push_back(MakeSweep(truth, twin, 80, 3, 20.0));
    sweeps.push_back(MakeSweep(Truth(99), gemmi::Op::identity(), 50, 4, 20.0));   // another crystal

    const auto relation = RelateJointSweeps(sweeps);
    REQUIRE(relation.reference == 0);
    CHECK(relation.sweeps[0].included);
    REQUIRE(relation.sweeps[1].included);
    CHECK(relation.sweeps[1].cc > 0.99);
    CHECK(relation.sweeps[1].identity_cc < 0.5);
    // the operator found takes sweep 2's indices back onto the reference's (up to the Laue group)
    const auto back = HklOperator(relation.sweeps[1].cob).apply_to_hkl(twin.apply_to_hkl({{3, 1, 2}}));
    CHECK(P4Key(back[0], back[1], back[2]) == P4Key(3, 1, 2));
    CHECK(relation.sweeps[1].decision == "isomorphous");
    // another crystal's intensities correlate with the reference's on no axes
    CHECK_FALSE(relation.sweeps[2].included);
    CHECK(relation.sweeps[2].decision == "no axes");

    const auto input = BuildJointMergeInput(sweeps, relation);
    REQUIRE(input.segments.size() == 2);
    CHECK(input.segments[0].first_frame == 0);
    CHECK(input.segments[0].n_frames == 100);
    CHECK(input.segments[1].first_frame == 100);
    CHECK(input.segments[1].n_frames == 80);
    CHECK(input.segment_sweep == std::vector<int>{0, 1});
    REQUIRE(input.outcomes.size() == 180);
    // a full as the combine takes it: count I/c at correction c = var_per_I, variance var_bkg / c^2
    const Reflection *r = nullptr;
    for (const auto &o: input.outcomes)
        if (!o.reflections.empty()) { r = &o.reflections.front(); break; }
    REQUIRE(r != nullptr);
    CHECK(r->image_scale_corr == Catch::Approx(0.5));
    CHECK(r->var_bkg == Catch::Approx(16.0));
    CHECK(r->partiality == 1.0f);
}

TEST_CASE("RelateJointSweeps_DoubtfulSweepDecidedOnTheMerge", "[Rugnux]") {
    // Sweep 1: the same crystal measured noisily, its ratio uncertain; sweep 2: a crystal whose
    // intensities differ by a few percent from the reference's, measured well enough to show it. Both fall in the doubtful band, and
    // the held-out residual keeps the first and leaves out the second.
    const auto truth = Truth(1);
    auto shifted = truth;
    std::mt19937 rng(7);
    std::normal_distribution<double> change(0.0, 0.14);
    for (auto &[hkl, I]: shifted)
        I *= std::exp(change(rng));
    std::vector<JointMemberSweep> sweeps;
    sweeps.push_back(MakeSweep(truth, gemmi::Op::identity(), 100, 2, 50.0));
    sweeps.push_back(MakeSweep(truth, gemmi::Op::identity(), 100, 3, 1500.0));
    sweeps.push_back(MakeSweep(shifted, gemmi::Op::identity(), 100, 4, 100.0));

    const auto relation = RelateJointSweeps(sweeps);
    REQUIRE(relation.reference == 0);
    INFO("ratios " << relation.sweeps[1].iso_ratio << " +- " << relation.sweeps[1].iso_se << ", "
         << relation.sweeps[2].iso_ratio << " +- " << relation.sweeps[2].iso_se);
    CHECK(relation.sweeps[1].decision == "doubtful: kept");
    CHECK(relation.sweeps[1].included);
    CHECK(relation.sweeps[1].held_out_change < 0.0);
    CHECK(relation.sweeps[2].decision == "doubtful: left out");
    CHECK_FALSE(relation.sweeps[2].included);
    CHECK(relation.sweeps[2].held_out_change > 0.0);
}

TEST_CASE("RelateJointSweeps_ReferenceIsTheBestMeasuredSweepNotTheFinestResolution", "[Rugnux]") {
    // Sweep 1: the crystal measured well to 5 A. Sweep 2: the same reflections, and some finer ones, all of
    // them noise - what a lattice that integrated nothing but background to the edge of the detector merges,
    // with no ISa its error model could resolve. Its own merge reaches the finest resolution; the sweep
    // with a measured accuracy is the reference.
    const auto truth = Truth(1);
    std::vector<JointMemberSweep> sweeps;
    sweeps.push_back(MakeSweep(CoarserThan(truth, 5.0), gemmi::Op::identity(), 100, 2, 10.0));
    sweeps.push_back(MakeSweep(truth, gemmi::Op::identity(), 100, 3, 5000.0));
    sweeps[1].isa = NAN;
    REQUIRE(sweeps[1].d_min < sweeps[0].d_min);

    const auto relation = RelateJointSweeps(sweeps);
    INFO("sweep 2: cc " << relation.sweeps[1].cc << ", ratio " << relation.sweeps[1].iso_ratio << " +- "
         << relation.sweeps[1].iso_se << ", held-out " << relation.sweeps[1].held_out_change << " +- "
         << relation.sweeps[1].held_out_se << ", " << relation.sweeps[1].decision);
    CHECK(relation.reference == 0);
    CHECK(relation.sweeps[0].decision == "reference");
    CHECK_FALSE(relation.sweeps[1].included);
    CHECK(relation.sweeps[1].decision == "no axes");
}

TEST_CASE("RelateJointSweeps_SweepsAtTheSameEdgeAreTiedOnResolution", "[Rugnux]") {
    // Both sweeps stop at the same detector edge; the second's d_min is finer in the third decimal only, by
    // the reflections it happened to measure there. That is a tie, and the higher ISa (the first) decides it.
    const auto truth = Truth(1);
    std::vector<JointMemberSweep> sweeps;
    sweeps.push_back(MakeSweep(truth, gemmi::Op::identity(), 100, 2, 10.0));
    sweeps.push_back(MakeSweep(truth, gemmi::Op::identity(), 100, 3, 10.0));
    sweeps[0].isa = 40.0;
    sweeps[1].isa = 20.0;
    sweeps[1].d_min = sweeps[0].d_min * 0.995;

    CHECK(RelateJointSweeps(sweeps).reference == 0);
    // ... but a resolution finer beyond that is a better sweep.
    sweeps[1].d_min = sweeps[0].d_min * 0.95;
    CHECK(RelateJointSweeps(sweeps).reference == 1);
}

TEST_CASE("RelateJointSweeps_ReferenceIsASweepTheOthersAgreeWith", "[Rugnux]") {
    // Two sweeps of the crystal to 3 A, and a third with a resolved ISa reaching the finest resolution of
    // all whose intensities are another crystal's - what the crystal integrated in a wrong setting merges.
    // On its own it is the best sweep, but no other correlates with it: the reference is one of the two.
    const auto truth = Truth(1);
    std::vector<JointMemberSweep> sweeps;
    sweeps.push_back(MakeSweep(Truth(99), gemmi::Op::identity(), 100, 2, 10.0));
    sweeps.push_back(MakeSweep(CoarserThan(truth, 3.0), gemmi::Op::identity(), 100, 3, 10.0));
    sweeps.push_back(MakeSweep(CoarserThan(truth, 3.0), gemmi::Op::identity(), 100, 4, 20.0));
    REQUIRE(sweeps[0].d_min < 0.99 * sweeps[1].d_min);

    const auto relation = RelateJointSweeps(sweeps);
    CHECK(relation.reference == 1);
    CHECK(relation.sweeps[2].included);
    CHECK_FALSE(relation.sweeps[0].included);
}

TEST_CASE("RelateJointSweeps_ASweepThatKeptTheTwinOverlapIsLeftOut", "[Rugnux]") {
    // The reference's integration left out the reflections the other twin domain overlaps (index 2); the
    // third sweep's kept them. Its intensities agree elsewhere, so only the integration tells them apart.
    const auto truth = Truth(1);
    std::vector<JointMemberSweep> sweeps;
    for (uint32_t seed = 2; seed <= 4; ++seed)
        sweeps.push_back(MakeSweep(truth, gemmi::Op::identity(), 100, seed, 10.0));
    sweeps[0].isa = 200.0;
    sweeps[0].twin_overlap_index = sweeps[1].twin_overlap_index = 2;

    const auto relation = RelateJointSweeps(sweeps);
    REQUIRE(relation.reference == 0);
    CHECK(relation.sweeps[1].included);
    CHECK_FALSE(relation.sweeps[2].included);
    CHECK(relation.sweeps[2].decision == "twin overlap");
}

TEST_CASE("RelateJointSweeps_ASweepTheMergeCannotMeasureJoins", "[Rugnux]") {
    // A cell of a few dozen unique reflections: too few for the isomorphism ratio, and the held-out
    // residual of the merge moves by less than its own noise. Nothing measured refuses the sweep, so it
    // joins - the second measurement of the same reflections is what a small-molecule merge needs.
    std::map<std::array<int, 3>, double> small;
    int n = 0;
    for (const auto &[hkl, I]: Truth(1))
        if (n++ % 50 == 0)
            small[hkl] = I;
    REQUIRE(small.size() < 200);
    std::vector<JointMemberSweep> sweeps;
    sweeps.push_back(MakeSweep(small, gemmi::Op::identity(), 100, 2, 200.0));
    sweeps.push_back(MakeSweep(small, gemmi::Op::identity(), 100, 3, 300.0));

    const auto relation = RelateJointSweeps(sweeps);
    REQUIRE(relation.reference == 0);
    INFO("held-out change " << relation.sweeps[1].held_out_change << " +- " << relation.sweeps[1].held_out_se
         << " on " << relation.sweeps[1].held_out_n << " reflections");
    CHECK(std::isnan(relation.sweeps[1].iso_ratio));
    CHECK(std::isnan(relation.sweeps[1].held_out_change));
    CHECK(relation.sweeps[1].decision == "doubtful: kept");
    CHECK(relation.sweeps[1].included);
}

TEST_CASE("RelateJointSweeps_NoSweepMergedHasNoReference", "[Rugnux]") {
    // Small wedges of a weak crystal can each fail to index on their own: with no merge there is no reference
    // to relate the sweeps to, and none may be chosen from the sweeps that merged nothing.
    const std::vector<JointMemberSweep> sweeps(3);
    const auto relation = RelateJointSweeps(sweeps);
    CHECK(relation.reference == -1);
    REQUIRE(relation.sweeps.size() == 3);
    for (const auto &s: relation.sweeps) {
        CHECK(!s.included);
        CHECK(s.decision == "no merge");
    }
}

TEST_CASE("MeasureHeldOutGain_AScaleThatIsNotAScaleAndBFactorIsNotABias", "[Rugnux]") {
    // The same crystal measured twice, the second sweep's intensities and errors on a scale that rises 15 %
    // towards both ends of the resolution range - a shape a scale and a B factor cannot follow, which a
    // sweep's own scaling can leave behind. Put on the reference's scale shell by shell, it is the same
    // intensities, and adding it does not raise the held-out residual beyond the rise sweeps of one crystal
    // show. Brought on by a scale and a B factor alone, the shape left in it read as a rise of 25 %.
    const auto truth = Truth(1);
    const JointMemberSweep reference = MakeSweep(truth, gemmi::Op::identity(), 100, 2, 10.0);
    JointMemberSweep other = MakeSweep(truth, gemmi::Op::identity(), 100, 3, 10.0);
    float lo = INFINITY, hi = 0.0f;
    for (const ScaledFull &f: other.fulls) {
        lo = std::min(lo, 1.0f / (f.d * f.d));
        hi = std::max(hi, 1.0f / (f.d * f.d));
    }
    for (ScaledFull &f: other.fulls) {
        const float t = 2.0f * (1.0f / (f.d * f.d) - lo) / (hi - lo) - 1.0f;   // -1 to 1 over the range
        const float scale = 1.0f + 0.15f * t * t;
        f.I *= scale;
        f.sigma *= scale;
    }
    const HeldOutGain g = MeasureHeldOutGain({&reference.fulls}, {gemmi::Op::identity()}, other.fulls,
                                             gemmi::Op::identity(), P4());
    INFO("held-out change " << g.change << " +- " << g.se << " on " << g.n << " reflections");
    REQUIRE(std::isfinite(g.change));
    CHECK(g.change - 2.0 * g.se <= MIN_HELD_OUT_DEGRADATION);
}

namespace {

// An orthorhombic crystal on a lattice whose a and b are equal (80, 80, 40 A): its symmetry is mmm, its
// lattice's 4/mmm, so (k, h, -l) indexes it a second way, and a sweep's own run may write its axes in any
// order - the 40 A axis first or last, as the symmetry it called on its own data put it.
constexpr double OA = 80.0, OC = 40.0;

// The operator that moves a Miller index h to M h (apply_to_hkl).
gemmi::Op IndexOp(const std::array<std::array<int, 3>, 3> &m) {
    gemmi::Op op = gemmi::Op::identity();
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            op.rot[j][i] = m[i][j] * gemmi::Op::DEN;
    return op;
}
const gemmi::Op CYCLE = IndexOp({{{0, 0, 1}, {1, 0, 0}, {0, 1, 0}}});   // l,h,k: not its own inverse
const gemmi::Op TWIN = IndexOp({{{0, 1, 0}, {1, 0, 0}, {0, 0, -1}}});   // k,h,-l
const gemmi::Op SWAP = IndexOp({{{0, 0, 1}, {0, -1, 0}, {1, 0, 0}}});   // l,-k,h: the 40 A axis first, by an involution

std::array<int, 3> Abs(const gemmi::Op::Miller &h) {
    return {std::abs(h[0]), std::abs(h[1]), std::abs(h[2])};
}

// Intensities of the crystal's mmm-unique reflections, on its own axes (80, 80, 40).
std::map<std::array<int, 3>, double> OrthoTruth(uint32_t seed) {
    std::mt19937 rng(seed);
    std::exponential_distribution<double> wilson(1.0);
    std::map<std::array<int, 3>, double> t;
    for (int h = 0; h <= 12; ++h)
        for (int k = 0; k <= 12; ++k)
            for (int l = 0; l <= 6; ++l)
                if (h || k || l)
                    t[{h, k, l}] = 1000.0 * wilson(rng);
    return t;
}

// A sweep that writes the crystal's reflection h as `written_as`(h), its cell on those axes; four
// observations of every reflection with counting noise of `sigma`.
JointMemberSweep MakeOrthoSweep(const std::map<std::array<int, 3>, double> &truth, const gemmi::Op &written_as,
                                int n_frames, uint32_t seed, double sigma) {
    std::mt19937 rng(seed);
    std::normal_distribution<double> noise(0.0, sigma);
    JointMemberSweep s;
    s.n_frames = n_frames;
    const std::array<double, 3> length{OA, OA, OC};
    std::array<double, 3> written_length{};
    for (int j = 0; j < 3; ++j) {
        gemmi::Op::Miller e{0, 0, 0};
        e[j] = 1;
        const auto w = Abs(written_as.apply_to_hkl(e));
        for (int i = 0; i < 3; ++i)
            if (w[i] == 1)
                written_length[i] = length[j];
    }
    s.cell = UnitCell{static_cast<float>(written_length[0]), static_cast<float>(written_length[1]),
                      static_cast<float>(written_length[2]), 90, 90, 90};
    s.space_group = *gemmi::find_spacegroup_by_name("P 2 2 2");
    s.isa = 1000.0 / sigma;
    for (const auto &[hkl, I]: truth) {
        const auto m = written_as.apply_to_hkl({{hkl[0], hkl[1], hkl[2]}});
        const auto d = static_cast<float>(1.0 / std::sqrt((hkl[0] * hkl[0] + hkl[1] * hkl[1]) / (OA * OA)
                                                          + hkl[2] * hkl[2] / (OC * OC)));
        double sum = 0;
        for (int i = 0; i < 4; ++i) {
            ScaledFull f;
            f.h = m[0]; f.k = m[1]; f.l = m[2];
            f.I = static_cast<float>(I + noise(rng));
            f.sigma = static_cast<float>(sigma);
            f.image_number = static_cast<float>(rng() % n_frames);
            f.var_bkg = 4.0f;
            f.var_per_I = 0.5f;
            f.capture = 0.0f;
            f.d = d;
            s.fulls.push_back(f);
            sum += f.I;
        }
        MergedReflection r;
        r.h = m[0]; r.k = m[1]; r.l = m[2];
        r.I = static_cast<float>(sum / 4);
        r.sigma = static_cast<float>(sigma / 2);
        r.I_half[0] = (s.fulls[s.fulls.size() - 4].I + s.fulls[s.fulls.size() - 2].I) / 2;
        r.I_half[1] = (s.fulls[s.fulls.size() - 3].I + s.fulls[s.fulls.size() - 1].I) / 2;
        r.d = d;
        s.merged.push_back(r);
    }
    s.d_min = std::min_element(s.merged.begin(), s.merged.end(), [](const auto &a, const auto &b) {
        return a.d < b.d;
    })->d;
    return s;
}

// Of the fulls the joint merge input holds for sweep `k`, how many carry an intensity other than the
// crystal's at the index they were given (the reference writes the crystal's h as `ref_as`(h)); `total`
// is how many it holds.
size_t Misplaced(const JointMergeInput &input, int k, const std::map<std::array<int, 3>, double> &truth,
                 const gemmi::Op &ref_as, double sigma, size_t &total) {
    const gemmi::Op back = ref_as.inverse();
    size_t bad = 0;
    total = 0;
    for (size_t s = 0; s < input.segments.size(); ++s) {
        if (input.segment_sweep[s] != k)
            continue;
        for (int32_t f = 0; f < input.segments[s].n_frames; ++f)
            for (const Reflection &r: input.outcomes[input.segments[s].first_frame + f].reflections) {
                ++total;
                const auto it = truth.find(Abs(back.apply_to_hkl({{r.h, r.k, r.l}})));
                if (it == truth.end() || std::abs(r.I * r.prescaling_corr - it->second) > 6.0 * sigma)
                    ++bad;
            }
    }
    return bad;
}

}  // namespace

TEST_CASE("RelateJointSweeps_AxesInAnotherOrderAreMovedOntoTheReferences", "[Rugnux]") {
    // The reference and the other sweep write the crystal's axes in different orders. Where the change of
    // basis between them is a cyclic permutation (l,h,k one way, k,l,h the other) it is not its own
    // inverse, so the fulls must be moved by the operator the placement scored, not by its inverse; the
    // same with a twin law of the lattice composed in. An involution (l,-k,h) is the control.
    const auto truth = OrthoTruth(1);
    const std::vector<std::pair<gemmi::Op, gemmi::Op>> cases{
        {CYCLE, gemmi::Op::identity()},          // the reference 40/80/80, the other sweep 80/80/40
        {gemmi::Op::identity(), CYCLE},          // ... and the other way round
        {CYCLE, TWIN},                           // the other sweep also indexed the other way of the lattice
        {gemmi::Op::identity(), TWIN.combine(CYCLE)},
        {gemmi::Op::identity(), SWAP}};
    for (size_t c = 0; c < cases.size(); ++c) {
        const auto &[ref_as, other_as] = cases[c];
        INFO("case " << c);
        std::vector<JointMemberSweep> sweeps;
        sweeps.push_back(MakeOrthoSweep(truth, ref_as, 100, 2, 10.0));
        sweeps.push_back(MakeOrthoSweep(truth, other_as, 80, 3, 20.0));
        const gemmi::SpaceGroup &sg = sweeps[0].space_group;

        const auto relation = RelateJointSweeps(sweeps);
        REQUIRE(relation.reference == 0);
        const auto &s = relation.sweeps[1];
        INFO("cc " << s.cc << ", ratio " << s.iso_ratio << " +- " << s.iso_se << " on " << s.iso_n << ", "
             << s.decision);
        CHECK(s.cc > 0.99);
        CHECK(s.decision == "isomorphous");
        CHECK(s.included);

        // the isomorphism and held-out tests read the fulls on the same axes
        const SweepIsomorphism iso = MeasureSweepIsomorphism(sweeps[1].fulls, s.cob, sweeps[0].fulls,
                                                             gemmi::Op::identity(), sg);
        CHECK(iso.ratio > 0.98);
        const HeldOutGain g = MeasureHeldOutGain({&sweeps[0].fulls}, {gemmi::Op::identity()}, sweeps[1].fulls,
                                                 s.cob, sg);
        INFO("held-out " << g.change << " +- " << g.se << " on " << g.n);
        CHECK(g.change < MIN_HELD_OUT_DEGRADATION);

        // ... and so does the joint merge
        const auto input = BuildJointMergeInput(sweeps, relation);
        size_t total = 0;
        CHECK(Misplaced(input, 0, truth, ref_as, 10.0, total) == 0);
        CHECK(total == sweeps[0].fulls.size());
        CHECK(Misplaced(input, 1, truth, ref_as, 20.0, total) == 0);
        CHECK(total == sweeps[1].fulls.size());
    }
}

TEST_CASE("ConsensusTwinLaws_TheLawActsOnTheReferenceAxesAfterTheChangeOfBasis", "[Rugnux]") {
    // The reference writes the crystal 80/80/40, the other two sweeps 40/80/80 - the third also indexed the
    // other way of the lattice. Both are put on the reference's axes by the cyclic permutation alone; the
    // pairs then give the third the reference's twin law, which acts on the reference's axes, after the
    // change of basis.
    const auto truth = OrthoTruth(1);
    std::vector<JointMemberSweep> sweeps;
    sweeps.push_back(MakeOrthoSweep(truth, gemmi::Op::identity(), 100, 2, 10.0));
    sweeps.push_back(MakeOrthoSweep(truth, CYCLE, 80, 3, 20.0));
    sweeps.push_back(MakeOrthoSweep(truth, TWIN.combine(CYCLE), 80, 4, 20.0));

    JointSweepRelation relation;
    relation.reference = 0;
    relation.sweeps.resize(3);
    relation.sweeps[0].decision = "reference";
    for (auto &s: relation.sweeps) {
        s.included = true;
        s.cob = HklOperator(CYCLE.inverse());   // the change of basis that moves indices by CYCLE's inverse
    }
    relation.sweeps[0].cob = gemmi::Op::identity();
    ConsensusTwinLaws(sweeps, relation);

    const auto input = BuildJointMergeInput(sweeps, relation);
    for (int k = 0; k < 3; ++k) {
        INFO("sweep " << k);
        size_t total = 0;
        CHECK(Misplaced(input, k, truth, gemmi::Op::identity(), k == 0 ? 10.0 : 20.0, total) == 0);
        CHECK(total == sweeps[k].fulls.size());
    }
}

TEST_CASE("RelateJointSweeps_ASweepThatMergedNothingIsNeverTheReference", "[Rugnux]") {
    // Small wedges that found no lattice: no sweep resolved an ISa, none has a partner and none reports a
    // resolution, so nothing ranks them. The reference is still the one sweep that merged something - a sweep
    // with no merge has no space group to merge the others in.
    std::vector<JointMemberSweep> sweeps(3);
    sweeps[1] = MakeSweep(Truth(1), gemmi::Op::identity(), 100, 2, 10.0);
    sweeps[1].isa = NAN;
    sweeps[1].d_min = NAN;
    const auto relation = RelateJointSweeps(sweeps);
    CHECK(relation.reference == 1);
    CHECK(relation.sweeps[0].decision == "no merge");
    CHECK(relation.sweeps[2].decision == "no merge");
}

TEST_CASE("JointMergeOnReferenceAxes_ASmallWedgeInP1MeetsTheJointMergeOnTheSphere", "[Rugnux]") {
    // Two small wedges merged in P1 that share no reflection, and a joint merge of the crystal in P4 written
    // the other way of its lattice ((k,h,-l)). Expanded by P4 and put on the reference wedge's axes, the
    // joint merge holds every reflection of the other wedge, with the intensity the wedge measured.
    const auto truth = Truth(1);
    std::map<std::array<int, 3>, double> wedge_a, wedge_b;
    for (const auto &[hkl, I]: truth)
        (hkl[2] % 2 == 0 ? wedge_a : wedge_b)[hkl] = I;
    JointMemberSweep a = MakeSweep(wedge_a, gemmi::Op::identity(), 10, 2, 1.0);
    JointMemberSweep b = MakeSweep(wedge_b, gemmi::Op::identity(), 10, 3, 1.0);
    a.space_group = b.space_group = *gemmi::find_spacegroup_by_name("P 1");
    CHECK(std::isnan(ReferenceIntensityCC(b.merged, a.merged, a.space_group)));

    const gemmi::Op other_way = gemmi::parse_triplet("y,x,-z");
    const JointMemberSweep joint = MakeSweep(truth, other_way, 20, 4, 1.0);
    const auto on_a = JointMergeOnReferenceAxes(joint.merged, joint.cell, P4(), a);
    REQUIRE(!on_a.merged.empty());
    CHECK(ReferenceIntensityCC(b.merged, on_a.merged, a.space_group) > 0.99);
    CHECK(ReferenceIntensityCC(a.merged, on_a.merged, a.space_group) > 0.99);
    REQUIRE(on_a.group != nullptr);
    CHECK(on_a.group->xhm() == "P 4");
}

TEST_CASE("DetectorSettings_SweepsWithOneFileGeometryAreOneSetting", "[Rugnux]") {
    const auto sweep = [](double distance, double beam_x, double wavelength) {
        JointMemberSweep s;
        s.header_distance_mm = distance;
        s.header_beam_x_px = beam_x;
        s.header_beam_y_px = 500.0;
        s.header_wavelength_A = wavelength;
        return s;
    };
    std::vector<JointMemberSweep> sweeps{sweep(250.0, 1000.0, 1.0), sweep(200.0, 1000.0, 1.0),
                                         sweep(250.0, 1000.0, 1.0), sweep(250.0, 1001.0, 1.0),
                                         sweep(250.0, 1000.0, 0.9), sweep(NAN, NAN, NAN), sweep(200.0, 1000.0, 1.0)};
    const auto settings = DetectorSettings(sweeps);
    REQUIRE(settings.size() == 4);
    CHECK(settings[0] == std::vector<size_t>{0, 2});
    CHECK(settings[1] == std::vector<size_t>{1, 6});
    CHECK(settings[2] == std::vector<size_t>{3});
    CHECK(settings[3] == std::vector<size_t>{4});

    // One file distance, centre and wavelength, the detector swung to 2theta 10, 45 and 45 deg: two settings.
    std::vector<JointMemberSweep> swung{sweep(183.0, 517.5, 1.54), sweep(183.0, 517.5, 1.54), sweep(183.0, 517.5, 1.54)};
    swung[0].header_rot2_rad = 10.0 * PI / 180.0;
    swung[1].header_rot2_rad = swung[2].header_rot2_rad = 45.0 * PI / 180.0;
    const auto by_orientation = DetectorSettings(swung);
    REQUIRE(by_orientation.size() == 2);
    CHECK(by_orientation[0] == std::vector<size_t>{0});
    CHECK(by_orientation[1] == std::vector<size_t>{1, 2});
}

TEST_CASE("CellSpread_TheGeometryThatGivesOneCellToAllSweepsSpreadsLeast", "[Rugnux]") {
    // One crystal form, 60/60/40: at the right distance every sweep has it, at their own distances each is off by
    // its own walk; a sweep of another lattice (twice the volume) does not count.
    const auto sweeps_with = [](const std::vector<float> &scale) {
        std::vector<JointMemberSweep> s(scale.size());
        for (size_t k = 0; k < scale.size(); ++k)
            s[k].cell = UnitCell{A * scale[k], A * scale[k], C * scale[k], 90.0f, 90.0f, 90.0f};
        return s;
    };
    const std::vector<size_t> all{0, 1, 2, 3, 4};
    const auto right = sweeps_with({1.0f, 1.0002f, 0.9999f, 1.0001f, 1.26f});
    const auto walked = sweeps_with({1.012f, 1.015f, 1.009f, 1.013f, 1.26f});
    CHECK(CellSpread(right, all) < CellSpread(walked, all));
    CHECK(CellSpread(right, all) < 2e-4);
    CHECK(std::isnan(CellSpread(right, {})));
}

namespace {
// Sweeps of one 50/60/70 A crystal form, each in its own random orientation, every frame a still of it at the
// true distance: the spots where the detector shows them (with 0.2 px of noise), indexed as predicted.
// The detector tilted by rot1/rot2, which the files do not say (their tilt is 0).
std::vector<JointMemberSweep> SweepsAtDistance(double true_mm, double header_mm, int n_sweeps,
                                               double header_beam_x = 1000.0, double header_beam_y = 1000.0,
                                               float rot1_rad = 0.0f, float rot2_rad = 0.0f) {
    DiffractionExperiment exp;
    exp.IncidentEnergy_keV(WVL_1A_IN_KEV).BeamX_pxl(1000).BeamY_pxl(1000).DetectorDistance_mm(true_mm)
       .PoniRot1_rad(rot1_rad).PoniRot2_rad(rot2_rad);
    const CrystalLattice latt(50, 60, 70, 90, 90, 90);
    BraggPredictionSettings settings{.high_res_A = 2.0, .ewald_dist_cutoff = 0.001};
    std::mt19937 rng(11);
    std::uniform_real_distribution<float> u(-1.0f, 1.0f);
    std::normal_distribution<float> noise(0.0f, 0.2f);
    DiffractionExperiment header = exp;
    header.DetectorDistance_mm(header_mm).BeamX_pxl(header_beam_x).BeamY_pxl(header_beam_y).PoniRot1_rad(0).PoniRot2_rad(0);
    std::vector<JointMemberSweep> sweeps(n_sweeps);
    for (auto &s: sweeps) {
        s.header_geometry = header.GetDiffractionGeometry();
        const Coord axis = Coord(u(rng), u(rng), u(rng)).Normalize();
        const CrystalLattice oriented = latt.Multiply(RotMatrix(static_cast<float>(PI) * u(rng), axis));
        for (int f = 0; f < 4; f++) {
            const CrystalLattice frame_latt = oriented.Multiply(RotMatrix(0.02f * static_cast<float>(f), Coord(1, 0, 0)));
            BraggPrediction prediction;
            const int n = prediction.Calc(exp, frame_latt, settings);
            GeomRefineFrame frame;
            frame.lattice = frame_latt;
            frame.ordinal = f;
            for (int i = 0; i < n; i++) {
                const auto &r = prediction.GetReflections().at(i);
                frame.spots.push_back(GeomRefineSpot{r.predicted_x + noise(rng), r.predicted_y + noise(rng),
                                                     r.h, r.k, r.l, -1});
            }
            s.geometry_frames.push_back(frame);
        }
    }
    return sweeps;
}
}  // namespace

TEST_CASE("PooledSettingDistance_OneDistanceFromManyOrientations", "[Rugnux]") {
    const UnitCell cell{50, 60, 70, 90, 90, 90};
    const std::vector<size_t> all{0, 1, 2, 3, 4, 5, 6, 7};
    // The files' distance 1% long: the fit over all the sweeps finds the true one and predicts the held-out
    // frames' spots better.
    const auto wrong = SweepsAtDistance(150.0, 151.5, 8);
    const SettingDistance fitted = PooledSettingDistance(wrong, all, cell, 2);
    INFO("distance " << fitted.distance_mm << ", gain " << fitted.gain << " +- " << fitted.gain_se);
    CHECK(fitted.distance_mm == Catch::Approx(150.0).margin(0.1));
    CHECK(fitted.adopted);
    // The files' distance right: the fit stays there and gains nothing on frames it was not fitted to.
    const auto right = SweepsAtDistance(150.0, 150.0, 8);
    const SettingDistance kept = PooledSettingDistance(right, all, cell, 2);
    INFO("distance " << kept.distance_mm << ", gain " << kept.gain << " +- " << kept.gain_se << ", beam gain "
         << kept.beam_gain << " +- " << kept.beam_gain_se);
    CHECK(kept.distance_mm == Catch::Approx(150.0).margin(0.1));
    CHECK_FALSE(kept.adopted);
}

TEST_CASE("PooledSettingDistance_PrimitiveSweepsOfACentredCellCount", "[Rugnux]") {
    // The 50/60/70 A frames read as a C-centred cell: only h + k even reflections. Half of the sweeps indexed the
    // primitive cell of that lattice instead, as a short wedge does that shows no centring.
    auto sweeps = SweepsAtDistance(150.0, 151.5, 8);
    const gemmi::Op to_primitive = gemmi::Op{gemmi::centred_to_primitive('C'), {0, 0, 0}, 'x'}.inverse();
    for (size_t k = 0; k < sweeps.size(); ++k)
        for (GeomRefineFrame &f : sweeps[k].geometry_frames) {
            std::erase_if(f.spots, [](const GeomRefineSpot &sp) { return (sp.h + sp.k) % 2 != 0; });
            if (k % 2 == 0)
                continue;
            f.lattice = f.lattice.Multiply(BasisMatrix(to_primitive));
            for (auto &sp : f.spots) {
                const auto h = HklOperator(to_primitive).apply_to_hkl({{sp.h, sp.k, sp.l}});
                sp.h = h[0]; sp.k = h[1]; sp.l = h[2];
            }
        }
    const UnitCell cell{50, 60, 70, 90, 90, 90};
    const std::vector<size_t> all{0, 1, 2, 3, 4, 5, 6, 7};
    const SettingDistance centred_only = PooledSettingDistance(sweeps, all, cell, 2);
    const SettingDistance both = PooledSettingDistance(sweeps, all, cell, 2, 'C');
    INFO("frames " << centred_only.frames << " -> " << both.frames << ", distance " << both.distance_mm);
    CHECK(both.frames == 2 * centred_only.frames);
    CHECK(both.distance_mm == Catch::Approx(150.0).margin(0.1));
    CHECK(both.adopted);
}

TEST_CASE("ReferenceCCPlaces_ACorrelationThatCouldNotBeMeasuredPlacesNothing", "[Rugnux]") {
    CHECK(ReferenceCCPlaces(0.9));
    CHECK(ReferenceCCPlaces(MIN_REFERENCE_CC));
    CHECK_FALSE(ReferenceCCPlaces(MIN_REFERENCE_CC - 0.01));
    CHECK_FALSE(ReferenceCCPlaces(NAN));
}

namespace {
// How far a reflection drifts, in log intensity, between the first and the last sweep (one standard deviation).
constexpr double DOSE_DAMAGE = 0.17;

// Nine sweeps of one crystal, each at a higher dose: every reflection drifts away from the first sweep's value
// along its own direction, in proportion to the dose. `best` is the sweep the relation takes as its reference.
std::vector<JointMemberSweep> DoseSeries(size_t best) {
    const auto truth = Truth(1);
    std::mt19937 rng(5);
    std::normal_distribution<double> damage(0.0, DOSE_DAMAGE);
    std::map<std::array<int, 3>, double> direction;
    for (const auto &[hkl, I]: truth)
        direction[hkl] = damage(rng);
    std::vector<JointMemberSweep> sweeps;
    for (size_t j = 0; j < 9; ++j) {
        auto dosed = truth;
        for (auto &[hkl, I]: dosed)
            I *= std::exp(static_cast<double>(j) / 8.0 * direction[hkl]);
        sweeps.push_back(MakeSweep(dosed, gemmi::Op::identity(), 100, 10 + static_cast<uint32_t>(j), 40.0));
    }
    sweeps[best].isa = 100.0;   // the one the relation takes as its reference
    return sweeps;
}
}  // namespace

TEST_CASE("RelateJointSweeps_ADoseSeriesIsJudgedAgainstAllOfItNotTheReferencesEnd", "[Rugnux]") {
    // Judged against the sweeps most like the reference, the four at the other end of the dose series were left
    // out; against all the others, every sweep joins but the one at the far end, which differs from the whole
    // series' merge by half its drift - with the reference at either end.
    for (const size_t best : {size_t{0}, size_t{8}}) {
        const auto sweeps = DoseSeries(best);
        const auto relation = RelateJointSweeps(sweeps);
        REQUIRE(relation.reference == static_cast<int>(best));
        const size_t far_end = best == 0 ? 8 : 0;
        for (size_t k = 0; k < sweeps.size(); ++k) {
            const auto &s = relation.sweeps[k];
            INFO("reference " << best << ", sweep " << k << ": ratio " << s.iso_ratio << " +- " << s.iso_se << ", "
                 << s.decision << ", held-out " << s.held_out_change << " +- " << s.held_out_se);
            if (k != far_end)
                CHECK(s.included);
        }
    }
    // A crystal that is not this one, among them, is still left out.
    auto sweeps = DoseSeries(8);
    sweeps.push_back(MakeSweep(Truth(99), gemmi::Op::identity(), 100, 40, 40.0));
    const auto relation = RelateJointSweeps(sweeps);
    CHECK_FALSE(relation.sweeps.back().included);
}

TEST_CASE("SweepSeriesPlace_TheSeriesAndTheFirstFrame", "[Rugnux]") {
    CHECK(SweepSeriesPlace("/no/such/dir/xtal_2_00101.cbf") == std::pair<std::string, int64_t>{"/no/such/dir/xtal_2_#.cbf", 101});
    CHECK(SweepSeriesPlace("/no/such/dir/run_master.h5").second == -1);
}

TEST_CASE("RelateJointSweeps_TheReferenceIsTheEarliestPieceOfOneSweep", "[Rugnux]") {
    // Pieces of one sweep in a dose series, the last one the best measured: the reference is walked back to the
    // first piece. The same pieces as separate crystals (no series) keep the best measured one.
    for (const bool one_sweep : {true, false}) {
        auto sweeps = DoseSeries(8);
        for (size_t j = 0; j < sweeps.size(); ++j) {
            sweeps[j].series = one_sweep ? "/data/xtal_1_#.cbf" : "";
            sweeps[j].series_first = one_sweep ? 1 + 100 * static_cast<int64_t>(j) : -1;
        }
        const auto relation = RelateJointSweeps(sweeps);
        CHECK(relation.reference == (one_sweep ? 0 : 8));
    }
}

TEST_CASE("PooledSettingDistance_TheBeamCentreWithIt", "[Rugnux]") {
    const UnitCell cell{50, 60, 70, 90, 90, 90};
    const std::vector<size_t> all{0, 1, 2, 3, 4, 5, 6, 7};
    // The files' beam centre 3 px off in x and y, the distance right: the fit finds the centre, which predicts the
    // held-out frames better than the files' geometry does, and is adopted on that, with the distance fitted beside
    // it, which is the files'.
    const auto off = SweepsAtDistance(150.0, 150.0, 8, 1003.0, 997.0);
    const SettingDistance fitted = PooledSettingDistance(off, all, cell, 2);
    INFO("beam " << fitted.beam_x_px << ", " << fitted.beam_y_px << ", beam gain " << fitted.beam_gain
         << " +- " << fitted.beam_gain_se << ", distance gain " << fitted.gain << " +- " << fitted.gain_se);
    CHECK(fitted.beam_x_px == Catch::Approx(1000.0).margin(0.2));
    CHECK(fitted.beam_y_px == Catch::Approx(1000.0).margin(0.2));
    CHECK(fitted.distance_mm == Catch::Approx(150.0).margin(0.1));
    CHECK(fitted.adopted);
    CHECK_FALSE(fitted.tilt_adopted);
}

TEST_CASE("PooledSettingDistance_HoldsTheTiltTheSweepsRefined", "[Rugnux]") {
    const UnitCell cell{50, 60, 70, 90, 90, 90};
    const std::vector<size_t> all{0, 1, 2, 3, 4, 5, 6, 7};
    // The detector tilted by 1 and -1 deg, close to the crystal (wide angles, where a tilt shows), the files' tilt 0
    // and their distance right; each sweep's own run refined the tilt and ended at the true distance and direct beam.
    const float rot1 = 1.0f * static_cast<float>(PI) / 180.0f, rot2 = -1.0f * static_cast<float>(PI) / 180.0f;
    auto sweeps = SweepsAtDistance(60.0, 60.0, 8, 1000.0, 1000.0, rot1, rot2);
    DiffractionGeometry tilted = *sweeps[0].header_geometry;
    tilted.PoniRot1_rad(rot1).PoniRot2_rad(rot2);
    const auto [direct_x, direct_y] = tilted.GetDirectBeam_pxl();
    for (auto &w : sweeps) {
        w.beam_x_px = direct_x;
        w.beam_y_px = direct_y;
        w.distance_mm = 60.0;
    }
    // Started at the files' tilt (the sweeps' runs did not say theirs): the beam fitted alone takes up what it can of
    // the tilt and is adopted, and the tilt fitted beside the distance gains beyond it and is found.
    const SettingDistance untilted = PooledSettingDistance(sweeps, all, cell, 2);
    INFO("from the files' tilt: distance " << untilted.distance_mm << ", tilt " << untilted.fitted_rot1_rad << ", "
         << untilted.fitted_rot2_rad << ", tilt gain " << untilted.tilt_gain << " +- " << untilted.tilt_gain_se);
    CHECK(untilted.adopted);
    CHECK(untilted.tilt_adopted);
    CHECK(untilted.distance_mm == Catch::Approx(60.0).margin(0.02));
    CHECK(untilted.fitted_rot1_rad == Catch::Approx(rot1).margin(0.05 * PI / 180.0));
    CHECK(untilted.fitted_rot2_rad == Catch::Approx(rot2).margin(0.05 * PI / 180.0));
    // At the sweeps' tilt the fit finds the beam where the tilt puts it and the files' distance, and is adopted.
    for (auto &w : sweeps) {
        w.rot1_rad = rot1;
        w.rot2_rad = rot2;
    }
    const SettingDistance fitted = PooledSettingDistance(sweeps, all, cell, 2);
    INFO("at the sweeps' tilt: distance " << fitted.distance_mm << ", beam " << fitted.beam_x_px << ", "
         << fitted.beam_y_px << ", beam gain " << fitted.beam_gain << " +- " << fitted.beam_gain_se
         << ", distance gain " << fitted.gain << " +- " << fitted.gain_se);
    CHECK(fitted.distance_mm == Catch::Approx(60.0).margin(0.02));
    CHECK(fitted.beam_x_px == Catch::Approx(1000.0).margin(0.2));
    CHECK(fitted.beam_y_px == Catch::Approx(1000.0).margin(0.2));
    CHECK(fitted.rot1_rad == Catch::Approx(rot1));
    CHECK(fitted.adopted);
}

TEST_CASE("RelateJointSweeps_InTheJointGroupOnlyTheRealTwinLawIsOffered", "[Rugnux]") {
    // Three sweeps of a 4/m crystal on a 4/mmm lattice, each merged on its own in P1, the third indexed the other
    // way of the lattice. Compared in the joint merge's group P4, the only law left to choose is (k,h,-l), and the
    // third sweep is put back by it.
    const auto truth = Truth(1);
    const gemmi::Op other_way = gemmi::parse_triplet("y,x,-z");
    std::vector<JointMemberSweep> sweeps;
    sweeps.push_back(MakeSweep(truth, gemmi::Op::identity(), 100, 2, 10.0));
    sweeps.push_back(MakeSweep(truth, gemmi::Op::identity(), 100, 3, 20.0));
    sweeps.push_back(MakeSweep(truth, other_way, 100, 4, 20.0));
    for (auto &w: sweeps)
        w.space_group = *gemmi::find_spacegroup_by_name("P 1");
    CHECK(ReindexAmbiguityOperators(sweeps[0].cell, sweeps[0].space_group).size() == 7);
    CHECK(ReindexAmbiguityOperators(sweeps[0].cell, P4()).size() == 1);
    CHECK(ReindexAmbiguityOperators(sweeps[0].cell, *gemmi::find_spacegroup_by_name("P 4 2 2")).empty());

    const auto relation = RelateJointSweeps(sweeps, nullptr, &P4());
    REQUIRE(relation.reference == 0);
    REQUIRE(relation.group.has_value());
    CHECK(RelationGroup(sweeps, relation).xhm() == "P 4");
    for (size_t k = 1; k < 3; ++k) {
        INFO("sweep " << k << ": " << relation.sweeps[k].decision << ", CC " << relation.sweeps[k].cc);
        CHECK(relation.sweeps[k].included);
        CHECK(relation.sweeps[k].cc > 0.99);
    }
    const auto back = HklOperator(relation.sweeps[2].cob).apply_to_hkl(other_way.apply_to_hkl({{3, 1, 2}}));
    CHECK(P4Key(back[0], back[1], back[2]) == P4Key(3, 1, 2));
}

TEST_CASE("PooledSettingDistance_StartsWhereTheSweepsPutTheBeam", "[Rugnux]") {
    // The files' beam centre 30 px off, more than the fit moves it, and their cell 1.5% long, as a short sweep's
    // own run leaves it: the sweeps' own runs found the centre (their distance 2 mm long), and the fit starts there.
    // The fitted beam is adopted, with the distance fitted beside it, which is the files' true one.
    const std::vector<size_t> all{0, 1, 2, 3, 4, 5, 6, 7};
    auto sweeps = SweepsAtDistance(150.0, 150.0, 8, 1000.0, 1030.0);
    for (auto &w: sweeps) {
        w.beam_x_px = 1000.3;
        w.beam_y_px = 999.8;
        w.distance_mm = 152.0;
    }
    const SettingDistance fitted = PooledSettingDistance(sweeps, all, UnitCell{50.75, 60.9, 71.05, 90, 90, 90}, 2);
    INFO("distance " << fitted.distance_mm << ", beam " << fitted.beam_x_px << ", " << fitted.beam_y_px);
    CHECK(fitted.distance_mm == Catch::Approx(150.0).margin(0.1));
    CHECK(fitted.beam_x_px == Catch::Approx(1000.0).margin(0.2));
    CHECK(fitted.beam_y_px == Catch::Approx(1000.0).margin(0.2));
    CHECK(fitted.adopted);
}

namespace {
// Sweeps of one crystal, each carrying an error of its own in every reflection (its scales, partialities and
// absorption as it got them wrong): shared by the two halves of that sweep, not by another sweep.
std::vector<JointMemberSweep> SweepsWithTheirOwnError(const std::map<std::array<int, 3>, double> &truth, int n,
                                                     double own_error, uint32_t seed) {
    std::mt19937 rng(seed);
    std::normal_distribution<double> error(0.0, own_error);
    std::vector<JointMemberSweep> sweeps;
    for (int k = 0; k < n; ++k) {
        auto measured = truth;
        for (auto &[hkl, I]: measured)
            I *= std::exp(error(rng));
        sweeps.push_back(MakeSweep(measured, gemmi::Op::identity(), 100, seed + 1 + static_cast<uint32_t>(k), 10.0));
    }
    sweeps[0].isa = 1000.0;   // the reference
    return sweeps;
}

std::map<std::array<int, 3>, double> AnotherForm(const std::map<std::array<int, 3>, double> &truth, double change) {
    auto other = truth;
    std::mt19937 rng(77);
    std::normal_distribution<double> d(0.0, change);
    for (auto &[hkl, I]: other)
        I *= std::exp(d(rng));
    return other;
}
}  // namespace

TEST_CASE("RelateJointSweeps_SweepsOfOneCrystalAreJudgedAgainstEachOther", "[Rugnux]") {
    const auto truth = Truth(1);
    // Every sweep with an error of its own: their ratios to the reference stand well below 1, and none is refused.
    const auto weak = SweepsWithTheirOwnError(truth, 9, 0.35, 100);
    const auto relation = RelateJointSweeps(weak);
    REQUIRE(relation.reference == 0);
    for (size_t k = 1; k < weak.size(); ++k) {
        const auto &s = relation.sweeps[k];
        INFO("sweep " << k << ": ratio " << s.iso_ratio << " +- " << s.iso_se << ", " << s.decision);
        CHECK(s.iso_ratio < 0.97);
        CHECK(s.decision != "not isomorphous");
        CHECK(s.included);
    }
    // Among them, a sweep of another crystal form, with the same kind of error of its own: refused.
    auto with_stranger = weak;
    auto stranger = SweepsWithTheirOwnError(AnotherForm(truth, 0.6), 1, 0.35, 300);
    with_stranger.push_back(stranger[0]);
    with_stranger.back().isa = 100.0 / 10.0;
    const auto mixed = RelateJointSweeps(with_stranger);
    const auto &s = mixed.sweeps.back();
    INFO("stranger: ratio " << s.iso_ratio << " +- " << s.iso_se << ", " << s.decision);
    CHECK_FALSE(s.included);
    for (size_t k = 1; k + 1 < with_stranger.size(); ++k)
        CHECK(mixed.sweeps[k].decision != "not isomorphous");
    // A form nearer this one, which the ratio leaves in doubt: the merge still leaves it out, among sweeps that all
    // raise the residual somewhat.
    auto with_near = weak;
    with_near.push_back(SweepsWithTheirOwnError(AnotherForm(truth, 0.3), 1, 0.35, 400)[0]);
    with_near.back().isa = 10.0;
    const auto near = RelateJointSweeps(with_near);
    const auto &n = near.sweeps.back();
    INFO("near form: ratio " << n.iso_ratio << " +- " << n.iso_se << ", " << n.decision << ", held-out "
         << n.held_out_change << " +- " << n.held_out_se);
    CHECK_FALSE(n.included);
    for (size_t k = 1; k + 1 < with_near.size(); ++k)
        CHECK(near.sweeps[k].included);
}

TEST_CASE("JointMergeOnReferenceAxes_ACentredMergeMeetsWedgesOnTheirReducedCell", "[Rugnux]") {
    // A C2 crystal (60/70/50, beta 100). Its wedges merge alone in P1 on the reduced primitive cell, whose axes are
    // no permutation of the conventional ones; the joint merge is in C2 on the conventional axes.
    const CrystalLattice conventional(60.0f, 70.0f, 50.0f, 90.0f, 100.0f, 90.0f);
    const CrystalLattice reduced = conventional.ToPrimitive('C').NiggliReduce();
    const auto mat = [](const CrystalLattice &l) {
        const Coord v[3] = {l.Vec0(), l.Vec1(), l.Vec2()};
        return gemmi::Mat33(v[0].x, v[0].y, v[0].z, v[1].x, v[1].y, v[1].z, v[2].x, v[2].y, v[2].z);
    };
    // A reduced index from a conventional one: h_reduced = P h, P the reduced axes in the conventional ones.
    const gemmi::Mat33 P = mat(reduced).multiply(mat(conventional).inverse());
    const auto to_reduced = [&](int h, int k, int l) {
        std::array<int, 3> out{};
        for (int i = 0; i < 3; ++i)
            out[i] = static_cast<int>(std::lround(P.a[i][0] * h + P.a[i][1] * k + P.a[i][2] * l));
        return out;
    };
    const gemmi::SpaceGroup &c2 = *gemmi::find_spacegroup_by_name("C 1 2 1");
    const gemmi::SpaceGroup &p1 = *gemmi::find_spacegroup_by_name("P 1");
    const auto key = [](int h, int k, int l) {   // C2 with Friedel: (h,k,l) (-h,k,-l) and their inverses
        std::array<int, 3> best{h, k, l};
        for (const std::array<int, 3> e: {std::array<int, 3>{-h, k, -l}, {-h, -k, -l}, {h, -k, l}})
            best = std::max(best, e);
        return best;
    };
    std::mt19937 rng(3);
    std::exponential_distribution<double> wilson(1.0);
    std::map<std::array<int, 3>, double> truth;
    JointMemberSweep a, b;
    std::vector<MergedReflection> joint;
    for (int h = -10; h <= 10; ++h)
        for (int k = -10; k <= 10; ++k)
            for (int l = -8; l <= 8; ++l) {
                if ((h + k) % 2 != 0 || !(h || k || l))
                    continue;
                const auto kk = key(h, k, l);
                if (!truth.contains(kk)) {
                    truth[kk] = 1000.0 * wilson(rng);
                    MergedReflection r;
                    r.h = kk[0]; r.k = kk[1]; r.l = kk[2];
                    r.I = static_cast<float>(truth[kk]);
                    r.sigma = 1.0f;
                    r.d = 2.0f;
                    joint.push_back(r);
                }
                // Two wedges in P1 on the reduced cell, sharing no reflection: one takes l even, the other l odd.
                MergedReflection w;
                const auto hr = to_reduced(h, k, l);
                w.h = hr[0]; w.k = hr[1]; w.l = hr[2];
                w.I = static_cast<float>(truth[kk]);
                w.sigma = 1.0f;
                w.d = 2.0f;
                (l % 2 == 0 ? a : b).merged.push_back(w);
            }
    a.cell = b.cell = reduced.GetUnitCell();
    a.space_group = b.space_group = p1;
    CHECK(CellMappingOperators(gemmi::UnitCell(a.cell.a, a.cell.b, a.cell.c, a.cell.alpha, a.cell.beta, a.cell.gamma),
                               gemmi::UnitCell(60, 70, 50, 90, 100, 90)).empty());
    const auto on_a = JointMergeOnReferenceAxes(joint, UnitCell{60, 70, 50, 90, 100, 90}, c2, a);
    REQUIRE(!on_a.merged.empty());
    CHECK(ReferenceIntensityCC(b.merged, on_a.merged, p1) > 0.99);
}

TEST_CASE("RelateJointSweeps_WedgesOnThePrimitiveCellOfACentredReferenceJoin", "[Rugnux]") {
    // A C2 crystal (60/70/50, beta 100): the reference sweep merged in C2 on the conventional axes, two wedges
    // merged alone in P1 on the primitive cell, which no change of basis of determinant 1 carries onto the
    // conventional one.
    const gemmi::SpaceGroup &c2 = *gemmi::find_spacegroup_by_name("C 1 2 1");
    const gemmi::SpaceGroup &p1 = *gemmi::find_spacegroup_by_name("P 1");
    const gemmi::Op to_primitive = gemmi::Op{gemmi::centred_to_primitive('C'), {0, 0, 0}, 'x'}.inverse();
    const UnitCell conventional{60, 70, 50, 90, 100, 90};
    const auto key = [](int h, int k, int l) {   // C2 with Friedel: (h,k,l) (-h,k,-l) and their inverses
        std::array<int, 3> best{h, k, l};
        for (const std::array<int, 3> e: {std::array<int, 3>{-h, k, -l}, {-h, -k, -l}, {h, -k, l}})
            best = std::max(best, e);
        return best;
    };
    std::mt19937 rng(5);
    std::exponential_distribution<double> wilson(1.0);
    std::map<std::array<int, 3>, double> truth;
    std::vector<JointMemberSweep> sweeps(3);
    for (int h = -10; h <= 10; ++h)
        for (int k = -10; k <= 10; ++k)
            for (int l = -8; l <= 8; ++l) {
                if ((h + k) % 2 != 0 || !(h || k || l))
                    continue;
                const auto kk = key(h, k, l);
                MergedReflection r;
                r.sigma = 1.0f;
                r.d = 2.0f;
                if (!truth.contains(kk)) {
                    truth[kk] = 1000.0 * wilson(rng);
                    r.h = kk[0]; r.k = kk[1]; r.l = kk[2];
                    r.I = static_cast<float>(truth[kk]);
                    sweeps[0].merged.push_back(r);
                }
                const auto p = HklOperator(to_primitive).apply_to_hkl({{h, k, l}});
                r.h = p[0]; r.k = p[1]; r.l = p[2];
                r.I = static_cast<float>(truth[kk]);
                sweeps[l % 2 == 0 ? 1 : 2].merged.push_back(r);
            }
    sweeps[0].cell = conventional;
    sweeps[0].space_group = c2;
    sweeps[0].isa = 20.0;
    for (size_t k = 1; k < 3; ++k) {
        sweeps[k].cell = CellInBasis(conventional, to_primitive);
        sweeps[k].space_group = p1;
        sweeps[k].isa = 0.0;
    }
    for (auto &s: sweeps) {
        s.n_frames = 25;
        s.d_min = 2.0;
    }
    REQUIRE(CellMappingOperators(gemmi::UnitCell(sweeps[1].cell.a, sweeps[1].cell.b, sweeps[1].cell.c,
                                                 sweeps[1].cell.alpha, sweeps[1].cell.beta, sweeps[1].cell.gamma),
                                 gemmi::UnitCell(60, 70, 50, 90, 100, 90)).empty());

    const auto relation = RelateJointSweeps(sweeps);
    REQUIRE(relation.reference == 0);
    for (size_t k = 1; k < 3; ++k) {
        INFO("sweep " << k << ": " << relation.sweeps[k].why_left_out);
        CHECK(relation.sweeps[k].included);
        CHECK(relation.sweeps[k].cc > 0.99);
        // its indices, moved by the change of basis found, name the reference's reflections
        const auto on_ref = ReindexReflections(sweeps[k].merged, HklOperator(relation.sweeps[k].cob));
        CHECK(ReferenceIntensityCC(on_ref, sweeps[0].merged, c2) > 0.99);
    }
}

TEST_CASE("JointMergeHostBytes_GrowsWithTheSweepsAndCountsBothWidths", "[Rugnux]") {
    // One width: the merge's input and engine per full. A second width on any sweep: every sweep's fulls under
    // both are held beside it. Each sweep added only adds.
    const size_t per_full = sizeof(Reflection) + RotationScaleMerge::HostBytesPerObservation(false);
    std::vector<JointMemberSweep> sweeps(2);
    sweeps[0].fulls.resize(1000);
    sweeps[1].fulls.resize(500);
    CHECK(JointMergeHostBytes(sweeps) == 1500 * per_full);
    sweeps[1].rocking_width_fulls.resize(600);
    CHECK(JointMergeHostBytes(sweeps) == 1600 * per_full + 2100 * sizeof(ScaledFull));
    size_t last = JointMergeHostBytes(sweeps);
    for (int k = 0; k < 3; ++k) {
        sweeps.emplace_back();
        sweeps.back().fulls.resize(100);
        CHECK(JointMergeHostBytes(sweeps) > last);
        last = JointMergeHostBytes(sweeps);
    }
}

TEST_CASE("PredictedJointMergeHostBytes_OneSweepTakenOverTheRotationOfAll", "[Rugnux]") {
    // A sweep of 1000 fulls over 90 deg, of four sweeps covering 360 deg: four times its own need, the same
    // need JointMergeHostBytes gives for four such sweeps. With a second width, both widths are held.
    std::vector<JointMemberSweep> four(4);
    for (auto &m : four)
        m.fulls.resize(1000);
    CHECK(PredictedJointMergeHostBytes(four[0], 90.0, 360.0) == JointMergeHostBytes(four));
    for (auto &m : four)
        m.rocking_width_fulls.resize(1200);
    CHECK(PredictedJointMergeHostBytes(four[0], 90.0, 360.0) == JointMergeHostBytes(four));
    // A rotation that is not known predicts nothing.
    CHECK(PredictedJointMergeHostBytes(four[0], 0.0, 360.0) == 0);
}

TEST_CASE("JointSegmentIce_EachSegmentItsSweepsIce", "[Rugnux]") {
    // Sweep 2 found ice, sweep 1 did not; the merge holds sweep 2 first, then sweep 1, and not sweep 3.
    std::vector<JointMemberSweep> sweeps(3);
    sweeps[1].ice = SweepIce{.found = true, .ring_spots = 250.0, .control_spots = 100.0};
    sweeps[0].ice = SweepIce{.found = false, .ring_spots = 110.0, .control_spots = 100.0};
    JointMergeInput input;
    input.segment_sweep = {1, 0};
    const std::vector<SweepIce> ice = JointSegmentIce(sweeps, input);
    REQUIRE(ice.size() == 2);
    CHECK(ice[0].found);
    CHECK(ice[0].ring_spots == 250.0);
    CHECK_FALSE(ice[1].found);
}

TEST_CASE("PooledIce_OneMeasurementOverAllTheSweeps", "[Rugnux]") {
    // Two sweeps of one crystal, one just over the spot gate and one under it: pooled, the crystal's ratio is
    // the sums' ratio, as one run over all their frames would read it, and the score is the frames' mean.
    const std::vector<SweepIce> sweeps{
            {.found = true, .score_sum = 1000.0, .score_frames = 1000, .ring_spots = 210.0, .control_spots = 100.0},
            {.found = false, .score_sum = 3300.0, .score_frames = 3000, .ring_spots = 450.0, .control_spots = 300.0}};
    CHECK(*PooledIceSpotRatio(sweeps) == Catch::Approx(660.0 / 400.0));
    CHECK(*PooledIceScore(sweeps) == Catch::Approx(4300.0 / 4000.0));
    // Nothing measured: no evidence either way. Spots on the bands and none beside them: ice.
    CHECK_FALSE(PooledIceScore({SweepIce{}}).has_value());
    CHECK_FALSE(PooledIceSpotRatio({SweepIce{}}).has_value());
    CHECK(*PooledIceSpotRatio({SweepIce{.ring_spots = 5.0}}) == 1000.0f);
}

TEST_CASE("SweepsSideBySide_AsManyAsTheCPUsAndTheCardTake", "[Rugnux]") {
    constexpr size_t GB = 1'000'000'000;
    // A card of `total` that held `before`, and `sweep` more while one sweep's run ran alone.
    const auto card = [](size_t total, size_t before, size_t sweep) { return CardUse{total, before, before + sweep}; };
    // No GPU: one sweep for every eight CPUs, never more than the sweeps there are, never none.
    CHECK(SweepsSideBySide(100, 32, {}) == 4);
    CHECK(SweepsSideBySide(3, 32, {}) == 3);
    CHECK(SweepsSideBySide(100, 4, {}) == 1);
    CHECK(SweepsSideBySide(1000, 1024, {}) == MAX_SWEEPS_SIDE_BY_SIDE);
    // A 16 GB card takes as many sweeps of 3 GB as fit 12.8 GB, less what it held before them.
    CHECK(SweepsSideBySide(100, 32, {card(16 * GB, 0, 3 * GB)}) == 4);
    CHECK(SweepsSideBySide(100, 32, {card(16 * GB, 0, 5 * GB)}) == 2);
    CHECK(SweepsSideBySide(100, 32, {card(16 * GB, 4 * GB, 3 * GB)}) == 2);
    // One sweep that does not fit beside anything still runs.
    CHECK(SweepsSideBySide(100, 32, {card(16 * GB, 0, 14 * GB)}) == 1);
    CHECK(SweepsSideBySide(100, 32, {card(16 * GB, 15 * GB, 1 * GB)}) == 1);
}

// On several cards the runs' home cards go round them, so each card holds, per run sharing a home card, what one
// run held of all the cards together: as many as fit the fullest card that way, once on each card.
TEST_CASE("SweepsSideBySide_HomeCardsGoRoundTheCards", "[Rugnux]") {
    constexpr size_t GB = 1'000'000'000;
    const auto card = [](size_t total, size_t before, size_t sweep) { return CardUse{total, before, before + sweep}; };
    // 10 GB of 80 GB cards a run: 6 a card, on two cards 12 - unless the CPUs take fewer.
    CHECK(SweepsSideBySide(100, 128, {card(80 * GB, 0, 6 * GB), card(80 * GB, 0, 4 * GB)}) == 12);
    CHECK(SweepsSideBySide(100, 64, {card(80 * GB, 0, 6 * GB), card(80 * GB, 0, 4 * GB)}) == 8);
    CHECK(SweepsSideBySide(10, 128, {card(80 * GB, 0, 6 * GB), card(80 * GB, 0, 4 * GB)}) == 10);
    // The fullest card decides, on its own total less what it held before.
    CHECK(SweepsSideBySide(100, 128, {card(80 * GB, 0, 5 * GB), card(80 * GB, 44 * GB, 5 * GB)}) == 4);
    CHECK(SweepsSideBySide(100, 128, {card(80 * GB, 0, 5 * GB), card(40 * GB, 0, 5 * GB)}) == 6);
    // Four cards: 3 GB of 16 GB cards a run, 1 GB of each but card 0: twice on each card.
    CHECK(SweepsSideBySide(100, 128, {card(16 * GB, 0, 3 * GB), card(16 * GB, 0, 1 * GB), card(16 * GB, 0, 1 * GB),
                                      card(16 * GB, 0, 1 * GB)}) == 8);
    // A card that could not be read leaves it to the others; never none.
    CHECK(SweepsSideBySide(100, 128, {card(80 * GB, 0, 4 * GB), card(0, 0, 0)}) == 16);
    CHECK(SweepsSideBySide(100, 128, {card(16 * GB, 0, 10 * GB), card(16 * GB, 0, 10 * GB)}) == 1);
}

// A run's roles go on the cards from its home card on, round the cards; on one card, or none, all on card 0.
TEST_CASE("RoleCard_RolesGoRoundTheCardsFromTheHomeCard", "[Rugnux]") {
    for (int32_t role = 0; role < 4; ++role) {
        CHECK(RoleCard(0, role, 0) == 0);
        CHECK(RoleCard(0, role, 1) == 0);
        CHECK(RoleCard(3, role, 1) == 0);
    }
    // Four cards: home 0 is the layout as it always was, home 2 the same turned by two.
    CHECK(RoleCard(0, 0, 4) == 0);
    CHECK(RoleCard(0, 3, 4) == 3);
    CHECK(RoleCard(2, 0, 4) == 2);
    CHECK(RoleCard(2, 1, 4) == 3);
    CHECK(RoleCard(2, 2, 4) == 0);
    CHECK(RoleCard(2, 3, 4) == 1);
    // Threads' home cards (RunSweeps: RoleCard(t, 0, cards)) take every card in turn.
    CHECK(RoleCard(5, 0, 4) == 1);
    CHECK(RoleCard(5, 0, 3) == 2);
}

TEST_CASE("RockingWidthCopyCards_SpreadOverTheOtherCards", "[Rugnux]") {
    const size_t GB = size_t(1) << 30, card = 16 * GB, reserved = 3 * GB, engine = 4 * GB;
    using V = std::vector<int32_t>;
    // Four cards, home 0, the engine on card 0: two candidates on cards 1 and 2.
    CHECK(RockingWidthCopyCards({{1, card, 0}, {2, card, 0}, {3, card, 0}}, 2, engine, reserved) == V{1, 2});
    // A merge made ahead and not taken still holds card 2: the second copy goes on card 3.
    CHECK(RockingWidthCopyCards({{1, card, 0}, {2, card, 1}, {3, card, 0}}, 2, engine, reserved) == V{1, 3});
    // Every other card holds one: from card 1 on, in their order.
    CHECK(RockingWidthCopyCards({{1, card, 1}, {2, card, 1}, {3, card, 1}}, 2, engine, reserved) == V{1, 2});
    // Two cards: both candidates on card 1, where two engines and the reserve fit 16 GB ...
    CHECK(RockingWidthCopyCards({{1, card, 0}}, 2, engine, reserved) == V{1, 1});
    // ... one where only one does (it merges both, one after the other), none where none does.
    CHECK(RockingWidthCopyCards({{1, card, 0}}, 2, 7 * GB, reserved) == V{1});
    CHECK(RockingWidthCopyCards({{1, card, 0}}, 2, 14 * GB, reserved).empty());
    // Home card 2 of four: the roles' cards in their order, as the caller lists them.
    CHECK(RockingWidthCopyCards({{3, card, 0}, {0, card, 0}, {1, card, 0}}, 2, engine, reserved) == V{3, 0});
    // No more copies than asked (the host budget's count), and none asked, none made.
    CHECK(RockingWidthCopyCards({{1, card, 0}, {2, card, 0}, {3, card, 0}}, 1, engine, reserved) == V{1});
    CHECK(RockingWidthCopyCards({{1, card, 0}}, 0, engine, reserved).empty());
    // A smaller card beside a larger one takes what fits its own total.
    CHECK(RockingWidthCopyCards({{1, 8 * GB, 0}, {2, card, 0}}, 3, engine, reserved) == V{1, 2, 2});
}


TEST_CASE("KeepEverySweep_JoinsTheSweepsLeftOutOnTheirIntensitiesOnly", "[Rugnux]") {
    JointSweepRelation relation;
    for (const char *d: {"reference", "isomorphous", "not isomorphous", "doubtful: kept", "doubtful: left out",
                         "no axes", "no merge", "twin overlap"}) {
        JointSweepRelation::Sweep s;
        s.decision = d;
        s.included = s.decision == "reference" || s.decision == "isomorphous" || s.decision == "doubtful: kept";
        if (!s.included)
            s.why_left_out = "a reason";
        relation.sweeps.push_back(s);
    }
    KeepEverySweep(relation);
    const std::vector<bool> included{true, true, true, true, true, false, false, false};
    for (size_t k = 0; k < included.size(); ++k)
        CHECK(relation.sweeps[k].included == included[k]);
    CHECK(relation.sweeps[2].decision == "not isomorphous (kept: --sweeps all)");
    CHECK(relation.sweeps[2].why_left_out.empty());
    CHECK(relation.sweeps[4].decision == "doubtful: left out (kept: --sweeps all)");
    CHECK(relation.sweeps[5].why_left_out == "a reason");
}


TEST_CASE("PooledSettingDistance_ADetectorSwungTo45Deg", "[Rugnux]") {
    // The detector swung to 2theta 45 deg, as the files say, and the files' distance 2% short; the sweeps' own runs
    // ended at the true distance and direct beam. Held at the files' distance the spots index nowhere, so only the
    // fitted distance predicts them: it is adopted.
    const UnitCell cell{50, 60, 70, 90, 90, 90};
    const std::vector<size_t> all{0, 1, 2, 3, 4, 5, 6, 7};
    const float swing = 45.0f * static_cast<float>(PI) / 180.0f;
    auto sweeps = SweepsAtDistance(150.0, 147.0, 8, 1000.0, 1000.0, 0.0f, swing);
    DiffractionGeometry truth = *sweeps[0].header_geometry;
    truth.PoniRot2_rad(swing).DetectorDistance_mm(150.0f);
    const auto [direct_x, direct_y] = truth.GetDirectBeam_pxl();
    for (auto &w : sweeps) {
        w.header_geometry->PoniRot2_rad(swing);
        w.distance_mm = 150.0;
        w.beam_x_px = direct_x;
        w.beam_y_px = direct_y;
        w.rot1_rad = 0.0;
        w.rot2_rad = swing;
    }
    const SettingDistance fitted = PooledSettingDistance(sweeps, all, cell, 2);
    INFO("distance " << fitted.distance_mm << ", beam " << fitted.beam_x_px << ", " << fitted.beam_y_px
         << ", distance gain " << fitted.gain << " +- " << fitted.gain_se);
    CHECK(fitted.distance_mm == Catch::Approx(150.0).margin(0.2));
    CHECK(fitted.beam_x_px == Catch::Approx(1000.0).margin(1.0));
    CHECK(fitted.beam_y_px == Catch::Approx(1000.0).margin(1.0));
    CHECK(fitted.adopted);
}

TEST_CASE("CellSpreadUncertainty_FromTheCellsOwnErrors", "[Rugnux]") {
    std::vector<JointMemberSweep> sweeps(3);
    for (auto &s : sweeps)
        s.cell = UnitCell{50, 60, 70, 90, 90, 90};
    CHECK(CellSpreadUncertainty(sweeps, {0, 1, 2}) == 0.0);
    // Every length 0.1% uncertain: a VolumeLength 0.1/sqrt(3) %, two cells' difference sqrt(2) times that.
    for (auto &s : sweeps) {
        CellEsd e;
        e.esd = {0.05, 0.06, 0.07, 0, 0, 0};
        s.cell_esd = e;
    }
    CHECK(CellSpreadUncertainty(sweeps, {0, 1, 2}) == Catch::Approx(std::sqrt(2.0) * 0.001 / std::sqrt(3.0)));
}

TEST_CASE("MergedSignal_StrongLessNegative", "[Rugnux]") {
    JointMemberSweep s;
    for (const float i_over_sigma : {5.0f, 2.0f, 1.0f, -1.0f, -3.0f}) {
        MergedReflection r;
        r.I = i_over_sigma;
        r.sigma = 1.0f;
        s.merged.push_back(r);
    }
    s.space_group = *gemmi::find_spacegroup_by_name("P 1");
    CHECK(MergedSignal(s) == 1);
    // In P 4, a general reflection stands for 4 on the P1 hemisphere, an axial 00l one for 1.
    JointMemberSweep p4;
    p4.space_group = *gemmi::find_spacegroup_by_name("P 4");
    MergedReflection general, axial;
    general.h = 1; general.k = 2; general.l = 3; general.I = 5.0f; general.sigma = 1.0f;
    axial.h = 0; axial.k = 0; axial.l = 3; axial.I = 5.0f; axial.sigma = 1.0f;
    p4.merged = {general, axial};
    CHECK(MergedSignal(p4) == 5);
}
