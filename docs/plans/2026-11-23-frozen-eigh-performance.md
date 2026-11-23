# Frozen-W eigensolver performance

The user chooses W-update cadence and validates it for their system/pulse;
T/10 and T/20 are example schedules, not automatic universal defaults.
Keep the physical window, cadence, occupied RT orbitals and rejection tests
unchanged during optimization.

Profile the immutable validated executable on the existing small Si input.
The 10-second W-update sample of one worker attributes approximately31% of
main-thread samples to ZLASR inside the QR eigensolver; dense products are
another major consumer. H-action count alone does not identify runtime cost.
Raw profiles remain under /private/tmp/si-w-profile-20261123.

First optimization: replace projected Hermitian ZHEEV by local ZHEEVD for
n>=64, reusing queried complex/real/integer workspaces within each frozen_solve.
The user supplies hsex_frozen_eigh_mib, a per-rank DC workspace budget (MiB).
Default0 preserves QR; no fixed machine-independent budget. Current full frozen
path runs one solver per MPI rank. Future concurrent solvers must share/divide
this rank budget. Query actual needed bytes, log chosen drivers and peak DC
workspace. Use the
existing low-memory ZHEEV algorithm for smaller matrices or excessive workspace
or allocation failure. Actual LAPACK failure does not trigger a hidden solver
fallback. Preserve finite/Hermiticity checks, original response certificates,
Gamma/dielectric positivity and W reciprocity. No dense real-space H is built,
no empty RT orbitals are introduced, no cross-time H/response is cached.

Verify phase-independent eigensystem reconstruction/orthogonality, degeneracy,
workspace reuse and bounded-memory fallback, finite/NaN/Inf/shape rejection.
Run existing native response/window/MPI regressions and HSE-on/off builds.
Audit source before each build and all application objects before new links/use.
Compare immutable old/new small-Si W, currents and per-update elapsed times
with each8 MPI x1 OMP/BLAS, at most two jobs. If accuracy/certificates fail,
reject the optimization. Consider further contraction/subspace reuse only after
measuring the new profile. No remote job/binary changes, no GS collection.

Completed Mac validation: positive test budget64 MiB/rank, queried/cached DC
workspace8.04494095 MiB/rank. Old/new sequential8-MPI4-fs Si runs both pass all
four W updates. Mean update38.45123525 ->28.57489775 s (1.34563x,25.68% less).
Maximum relative W difference5.94e-15; current relative L2 difference2.61e-15.
Observed maximum rank RSS1277.72 ->1317.17 MiB; the explicit workspace allowance
is not total process-memory enforcement. OpenBLAS native tests, Accelerate
registered screening/MPI tests, HSE-on/off builds, source/all-object audits and
read-only quality review pass. Fujitsu compilation was not performed locally.
The user selects cadence and resource allowance; no universal period/capacity
rule or default performance switch is imposed. Canonical records are in
calc2026/si-w-eigh-fast-20261123. No commit requested in this task.
