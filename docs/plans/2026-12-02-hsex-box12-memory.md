# Bounded-memory frozen HSEX for the LiF box12 pilot

User selected Mac-side RT memory reduction before Nk8/Nq4/box12 testing.
Keep Nr12, c1.9753, W[LDA], cutoff3Ha, eight MPI, occupied-only full-grid propagation.
No truncation, single-precision conversion or changed physical kernel is allowed.

Current estimates (global across MPI ranks): one real W array11.39GiB,
one complex pair/R or pair/k array22.78GiB. The old permanent arrays alone
exceed102GiB, and stage temporaries add at least91GiB; FFT and Peierls caches
increase the true footprint further. The Mac has64GiB.

Implementation sequence:
1. Introduce an explicit reusable pair-FFT workspace, leaving existing wrappers
   compatible. Test independent forward/inverse transforms, shifted uniform k,
   uneven ownership, serial/MPI and repeated initialization.
2. Stream global pair tiles through that workspace. Build current/initial/midpoint
   density tiles from stored occupied projected amplitudes, not full pair/R arrays.
   Read matching W tiles from the validated file; preserve exact transforms and
   all Peierls phases/derivatives, including tied images.
3. Avoid global pair/R gauge maps by a compact structured displacement lookup
   or bounded tile metadata. No replacement of tie averaging is permitted.
4. Keep the local-k Hermitian sigma matrix initially (22.78GiB globally atbox12),
   with bounded additional work buffers. Measure RSS and cap tiles by explicit
   per-rank memory budget; reject incompatible dynamic/restart modes explicitly
   until their equivalent streaming paths are implemented.
5. Verify small box4/6 action, energy, current, inversion and RT against the
   existing path. Then shortbox12 native RT and measured peak memory/timing;
   extend to the common spectral window only when capacity and correctness pass.

Only W generation is running now; no old high-memory box12 RT is queued.
Preserve previous unrelated TB coefficient changes and all historical evidence.
Audit source before build and every application object before executable use.
GS/W fields stay in scratch; collected records go to canonical calc2026.

Validation completed (2026-12-02, Mac, GNU, HSE/MPI enabled):
- Pair FFT direct-sum/roundtrip/reinitialization: MPI1/3/8 passed.
- Compact/full gauge on skew cells and tied images: max phase/derivative error5.20e-15.
- Midpoint action, current and energy against original path: MPI1/3, OMP12 passed.
- Related CTest cases: periodic_peierls, pair_workspaces,
  streamed_energy_current and cohsex_energy_current all passed.
- Native LiF box6, eight MPI,12steps: J relative difference9.13e-13 at64columns.
- Native box12 W[LDA], eight MPI,3steps: completed; summed sampled rank RSS
  peaked31.681GiB, steady step time44.58s. This does not verify a spectrum or
  long-time stability. An8192-step run would take about4.23days and was not launched.
- W[LDA] optical dielectric diagonal2.134229598, solve residual1.1012e-14.

The explicit tile-column input controls memory; no machine-dependent automatic
budget is selected. Frozen host k-only MPI is the supported prototype scope;
restart, checkpoints, ACE, COHSEX, W updates and decomposed currents are rejected.
Both application source and linked objects passed the PZHEEV prohibition audits.
Detailed records: canonical calc2026/lif-fixed-c-pilot-20261129/rt-comparison/
c19753-box12-k8-q4/REPORT.md (no GS or W fields collected).
