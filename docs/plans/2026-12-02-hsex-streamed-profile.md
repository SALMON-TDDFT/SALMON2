# Frozen-W streamed RT profiling and exact optimizations

Scope: the existing LiF Nr12³, Nk8³, Nq4³, box12³, cutoff3Ha, c1.9753,
W[LDA], eight MPI x one OMP case. Preserve full-grid occupied propagation,
exchange normalization, image averaging, current derivatives and every finite check.
Do not change existing production jobs or the physical screening model.
Base commit7990852; unrelated TB-mBJ coefficient changes remain uncommitted.

## Reference profiling

Add explicit per-workspace wall timers around prepare/allocation, outer products,
forward transforms, W reads and finite checks, gauge/kernel assembly, backward
transforms, sigma storage and Hermitianization. Each timed interval is exclusive
on one rank; the report takes a maximum across ranks per category. Their sum is
not a globally synchronized critical-path decomposition. Record total step time
separately, along with sum of rank RSS. Native source and all linked application
objects must pass PZHEEV audits before execution.

The three-step reference (timer-only instrumentation) took166.81s including
initialization. Rank0 step times were64.101,50.205,51.906s. The earlier uninstrumented
smoke test measured44.58s/steady step; cache/load/thermal variation is material.
Reference versus original current outputs were bitwise equal in the text records.

Reference category maxima, accumulated over all three steps (seconds):
prepare0.801, allocation0.367, outer products6.258, forward52.380,
W read/check19.876, gauge/kernel31.233, backward22.117, store1.330,
Hermitianize4.804. Thus transform/reorder/communication is the largest group,
followed by gauge/kernel and W I/O. These counters do not isolate MPI wait time.
An independent5s macOS stack sample also found strided FFT transposes, integer
image-coordinate work and file reads prominent; it is a sample, not a complete
phase-fraction estimate. Sampling occurred only during the first step.

## Exact changes

1. Cache-block FFT transpose/scale/redistribution loops in32x32 blocks.
   Maintain row ownership and initialize every padding entry in send buffers.
2. Tabulate phase, A derivative and tied-image multiplicity for unique extended
   regular-grid displacements. Per-axis extent is `(Nk_d+1)*boxes-1` on the full
   regular mesh. Box-pair offsets are made only for the current tile; R enters as
   a precomputed integer offset. No pair/R-sized map or approximation is added.
3. Reuse the displacement values only while A is exactly unchanged. Rebuild on
   any change. Bound optional cache bytes by two complex tile buffers per rank;
   return to the original scalar phase routine if the derived budget is exceeded.
   Invalid A, finite-check or allocation failures still cause collective rejection.
4. At a midpoint with exactly equal incoming/current A, form
   `0.5*(p*p^H + incoming*incoming^H)` before one forward FFT. This uses transform
   linearity and removes one FFT; no closeness tolerance is used. With different
   A, retain the separate offsets, two transforms and real-space average.

## Verification and limitations

- Direct FFT sums and roundtrip for MPI1/3/8, small and large tile sizes,
  three-dimensional k meshes, uneven and empty ownership and reinitialization.
- Repeat with four OMP threads, including data sizes above the parallel threshold.
- Compare compact/batched/full image phases and derivatives on skew cells/ties;
  reject NaN/Inf A and test the memory-budget fallback explicitly.
- Compare current, energy derivatives and midpoint operators with both same and
  different A against the legacy path; include full and partial tiles.
- Compare native box12 currents at matching time steps and record runtime/RSS.
  Initial optimized three-step trial (without midpoint FFT combination):
  steady mean38.56s, current relative difference2.03e-14. Timings for forward,
  gauge/kernel and backward dropped to39.670,9.109,16.566s over three steps.
- Final native run extends to six steps. This remains a performance/correctness
  smoke test, not a spectrum or long-time stability validation. Long RT has not
  been launched. Fujitsu compilation/performance is not established by Mac tests.

Canonical results: calc2026/lif-fixed-c-pilot-20261129/rt-comparison/
c19753-box12-k8-q4/profile-20261202/REPORT.md. GS and W fields remain in scratch.

Final verification (2026-12-02 JST):
- Five related CTest cases passed; MPI1/3/8 FFT tests also passed with4OMP.
- Expanded and scalar-fallback paths, NaN/Inf rejection, same-A and different-A
  midpoint actions, current derivatives and existing COHSEX behavior passed.
- Final native8MPI run completed6steps with combined_midpoints=6 and the expanded
  gauge cache active (derived budget226492416bytes/rank).
- Steps2–6:35.530,35.692,36.646,36.464,36.485s, mean36.163s.
  Relative to the historical44.580s this is18.88% shorter (1.233x speed).
  Fresh reference steps2–3 averaged51.056s; matched optimized steps2–3 averaged
  35.611s (30.25% shorter). Record both because the reference timing varies.
- Native current over the3common steps: max absolute difference1.1354e-18au,
  relative1.4344e-12. All6current records finite. This is not a long-time test.
- Sampled aggregate rank RSS peak32.174GiB versus31.682GiB in the fresh reference.
  OS file cache/other applications are additional. No full-W RAM cache was added.
- Source/all-object prohibition audits and final executable SHA check passed.
