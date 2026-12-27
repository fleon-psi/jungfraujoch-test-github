---
name: gpu-engine-parity
description: Write, port or review a GPU engine (CUDA or Metal) so that it gives the CPU engine's result - the arithmetic rules (no contraction, fixed reduction order, integer accumulators, shared formulas, Metal fast math off), how to test parity without a hand-written host mock, the engine table with each engine's parity status, the multi-GPU and GPU-memory rules, and notes for a future AMD/HIP port. Use when adding or changing a kernel, when a CPU and a GPU run disagree, or when a result depends on the card count.
---

# GPU engine parity

## Rule

The **CPU engine is the reference** for every GPU engine, CUDA and Metal. A GPU engine gives the CPU's
result bit for bit, or to a stated tolerance that a test checks and the table below lists with its reason.
A decision that flips between a CPU and a GPU run, or between one card and four, is a build-independence
defect (AGENTS.md): fix it at the core, never average or gate it away.

## Writing or porting a kernel

1. **Follow the host's arithmetic, operation by operation.** The host is built with `-ffp-contract=off`
   and the device with `--fmad=false` (root `CMakeLists.txt`), so plain `a * b + c` rounds twice on both.
   Never write `fma`/`__fma_rn` where the host has a multiply and an add; to spell a rounding out, use
   `__dadd_rn(acc, __dmul_rn(a, b))` (`__fadd_rn`/`__fmul_rn` in float). The one legitimate `fma` is an
   exact-remainder trick whose result equals the host's plain operation (e.g. the correctly rounded
   quotient in `FFTPeakSearch.h`).
2. **One formula, one place.** Put arithmetic both sides need in a header compiled by both
   (`__host__ __device__` under `__CUDACC__`, plain `inline` otherwise): `FFTPeakSearch.h`, `RockingSlice.h`,
   `BraggStencil.h`. For Metal, the same source spelled for both compilers: `BraggExp.h` (an exp of our own,
   because no GPU exp matches the CPU's).
3. **Same precision.** A float sum on the GPU against a double sum on the CPU is not parity. Apple GPUs
   have no double: a Metal engine either moves the CPU to the float arithmetic (as the Bragg profile fit
   does) or stays a stated gap.
4. **Fixed reduction order.** Each sum walks its terms in the host's order, or the host is changed to a
   fixed partition both can follow (blocks of a fixed size added in block order: `ParallelBlocks`,
   `ReductionBlocks`). No floating-point atomics. `simd_sum`/warp shuffles leave the order to the
   hardware: use a fixed butterfly the host can spell, or move the final sum to the host.
5. **Integer accumulators** where the data are counts or integer pixels (histograms, ring sums): exact in
   any order, and the cheap way to bit identity.
6. **Metal:** `options.fastMathEnabled = NO` and `#pragma clang fp contract(off)` in every library.
7. **Device math functions** (`atan2f`, `expf`, `cosf`, ...) are not the host's: keep them out of
   decisions, or replace them by a shared implementation; where they stay, state the ulp gap.
8. Output order: a kernel that appends at an atomic counter sorts its output into the host's order.

## Testing parity

- Run the **real** CPU engine and the GPU engine on the same input and compare with `memcmp` (or count
  differing elements and require zero). Never a hand-written mock of the host loop: if the host loop is
  buried in a larger function, move it into a function both the engine and the test call
  (`CorrectionSurfaceSums.h`).
- Where the gap is a library (cuFFT vs pocketfft), test the layers around it bit for bit (inputs, the
  formula applied to the GPU's own intermediate) and the end-to-end result to a stated tolerance
  (`FFTIndexerGPU_MatchesTheCPUEngine`).
- Show first that the test fails on the old code; a parity test that never failed proves nothing.
- CUDA cases run under the GPU lock (`share-gpu`); Metal cases are `[portable][Metal]` in
  `jfjoch_portable_test`, which the macOS CI job runs on every push. Nobody can run Metal on Linux:
  write the analysis and the patch for a Mac session, never change Metal code untested.

## Engine table

| GPU engine | CPU reference | Parity |
|---|---|---|
| BSLZ4 / CBF decode (`BSLZ4DecoderGPU`, `CBFDecoderGPU`) | host decoders | bit for bit (lossless) |
| Adaptive spot finder, spot extractor | `AdaptiveSpotFinder`, `SpotExtractor` | bit for bit (integer sums) |
| Hot pixels, Wilson outliers, ingest sort and cut | host passes | bit for bit |
| FFT indexer (`FFTIndexerGPU`) | `FFTIndexerCPU` | histograms, magnitudes, peak search bit for bit (`FFTPeakSearch.h`); only cuFFT vs pocketfft can still split a near-tie between two bins (none of 4096 directions in the test) |
| Beam centre by FFT | `BeamCenterFFTCPU` | to rounding (cuFFT) |
| ffbidx | `FFBIDXIndexerCPU` | to rounding (third-party kernels) |
| Rotation prediction (`BraggPredictionRotGPU`) | `BraggPredictionRot` | same rows, same order; delta_phi within 3 ulp (device `atan2f`, 87% identical); positions and corrections to rounding |
| Still prediction | `BraggPrediction` | to rounding (device math) |
| Bragg integration (CUDA) | `BraggIntegrationEngineCPU` | to rounding (summation order); acceptance and counts identical |
| Correction surfaces | `CorrectionSurfaceSums.h` | bit for bit |
| Per-frame scaling, combine, merge, error-model a/b | `RotationScaleMerge` | to rounding (last bits; a run never mixes the two paths) |
| Model density, bulk-solvent mask (CUDA) | `ModelGrid` | bit for bit |
| Refinement, rigid body, scale fit, MR (CUDA) | CPU engines | to rounding |
| Metal Bragg integration, model density, side-chain field, mask shrink | CPU engines | bit for bit |
| Metal atom gradient | `AtomGradientsFromMap` | a few parts in 1e5: float sums in lane order against double serial sums |
| Metal MR rotation function | `RotationFunction` | to rounding (1e-4, same best orientation): float against double, fast math on |

Change the row in the same commit as the engine; a row without a test is a claim, not a status.

## Multi-GPU

- Size and route decisions on the **card's total memory**, never on what happens to be free: free memory
  depends on who else runs, so the path would.
- No path chosen by timing (which copy finishes first, a probe's duration): the result then depends on load.
- A thread works on its caller's card: capture the device in the caller and set it first in the thread
  (`get_gpu()` / `set_gpu()`); a new thread starts on device 0.
- The result is identical at any card count. Check 1, 2, 3 and 4 cards when a change touches scheduling.

## GPU memory

No host spill. The footprint is decided up front; an automatic CPU fallback only where it clearly exceeds
the card. An out-of-memory error is fixed in the budget (fewer slots, free memory at start, retry), never
by advising `--no-gpu`.

## Towards AMD (HIP), briefly

Not a goal today and there is no AMD test host or CI, so an AMD engine would rot. What a port must solve:
64-wide wavefronts on data-centre cards and 64-bit lane masks on every card (our `0xffffffff` masks and
one-warp-per-block decode); `-ffp-contract=off` for device code; hipCUB ordering against our tests;
hipFFT with caller-owned workspaces. ffbidx stays on its CPU port.
