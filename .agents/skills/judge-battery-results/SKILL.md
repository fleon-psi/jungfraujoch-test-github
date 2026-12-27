---
name: judge-battery-results
description: Read a battery comparison and decide whether a rugnux change is a gain, a regression or noise - which metrics count and in what order, per-shell scoring, the single-set traps (bistable two-pass loop, last-shell CC1/2, pooled R_meas), and the merge rule. Use when reporting on a `battery.py compare`, reviewing an agent's battery claim, or deciding whether a branch can land.
---

# Judge battery results

The report format and the noise thresholds are described in `tools/battery/README.md` ("The
report", "Comparing runs"). This skill is about reading them.

## Order of evidence

1. **Anomalous signal** - peak height at known sites first (`check-anomalous-signal`), anomalous
   CC second. This is the owner's first criterion for low-resolution quality; a true anomalous gain
   is worth minor regressions elsewhere.
2. **R-free** of the placed model (open arm) and **low-resolution R_meas** (reference-range table).
   R-free from `--model` is a placement-only trend number; for publication the deposited model is
   used as given, refinement is for development only.
3. **Small molecules**: SHELXL R1 / wR2 / GooF.
4. Space-group and lattice verdicts are pass/fail and come before any metric, but read the
   `indistinguishable_alternative` and `ref_alternatives` cases as passes.
5. **ISa** is low priority: it measures the error model, not the data. Overall CC1/2 at low
   resolution cannot discriminate.

## Rules that stop a wrong verdict

- **Score per resolution shell, on signal-bearing shells.** Overall R_meas and overall CC1/2 are
  pooled over every shell, so any resolution-dependent scale (surface, decay, partiality) moves
  them without improving one reflection. A rising pooled R_meas can be an artefact leaving.
- **Never judge on last-shell CC1/2.** It is manufactured by outlier rejection and by the
  estimator's sensitivity to a few extreme merged intensities. Use the whole <I/sigma> curve and
  completeness paired with <I/sigma> (completeness up while <I/sigma> falls = admitting noise).
- **A big single-set gain is suspect until its log is read.** The two-pass loop is bistable on
  marginal crystals: a 1-6 um distance shift in post-refinement flips a few validation frames and
  the observation count with it. Before banking such a gain check the indexing rate, the
  validation frame count (`nfit`) and the refined distance in that set's log. It reproduces
  bit-for-bit, so "it reproduces" rules nothing out.
- **Match `-N` between arms.** Thread count alone moves R_meas, CC1/2 and ISa on the same data.
- **Internal consistency cannot validate removal.** R_meas/CC1/2/ISa improve when you drop data;
  only anomalous signal, R-free or paired refinement with a positive control can say the removal
  was right.
- **Knife-edge sets** (several in-house sets flip on tiny perturbations; the manifests mark known
  hard cases) carry little weight. Count how many sets show the symptom instead.
- **Judge generality.** A fix is good when it improves many sets, not when it rescues one.

## Deciding

- 1-2 regressed sets out of ~150 do not block landing on a reasonable aggregate; note them and
  revisit.
- Never exclude an explainable outlier: annotate it in the manifest (`reference_mismatch`, `note`,
  `unscored`) so the number stays visible with its explanation.
- A result that differs between a plain Release build and a `-march=x86-64-v3` build is a defect
  in the code, not a build question (`bisect-rugnux-regression`).
- Lead the write-up with the three evidence classes above, then wall time with its cache state.
  Keep private-arm identities out of anything that leaves the machine.
