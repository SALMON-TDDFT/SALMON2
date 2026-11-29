# Screening review hardening and separable grid phases

Preserve the explicitly adopted reduced approximation, output no-clobber policy,
physical kernels, occupied RT orbitals and response tolerances. Replace large
thread-private automatic arrays with worker-local allocated buffers and fatal-job
allocation rejection outside OMP regions (no callback collectives). Make optical body/velocity scratch and
the initial dense Hamiltonian allocation checked. Fail before H actions if the
spinor head output or its partial file already exists; never replace evidence.

Add a thread-safe integer reciprocal-grid phase helper to screen_math. Compute
three one-dimensional exponential tables, then form their tensor product in x-fast
order. Preserve k+q fold, sign and spinor duplication. Check dimensions, integer
products and finite outputs; no shared phase cache. Compare independently with
the old direct exponential formula, including general meshes and folded G.
Apply it to GS scalar/spinor/dense/reduced and full/single-q frozen vertices.
Measure phase-only time and end-to-end small-Si W/current, without concurrent
builds during timings. Mandatory source and all-object audits precede new builds
and executions. Run native/MPI regressions and HSE-on/off builds. Record remaining
FD, eigenpair threshold and small-local-k BLAS policy work separately; do not
silently tighten physics acceptance thresholds in this optimization.

Validation completed on Mac: phase oracle max1.696e-14, final3-repeat phase
benchmark median6.4x. Same Si8MPI×1OMP2fs, W max relative difference5.424e-14,
Jz relative L2 difference9.583e-13; W update14.4833→13.8934s (single paired
comparison). Native MPI aggregate and4 current/velocity CTest checks pass.
Head collision tests preserve existing final/partial files and reject with
zero H actions; old code fails the same test. HSE-on/off builds and audits
pass. No Fujitsu compilation or large-grid multiworker capacity test. Results:
calc2026/si-screen-hardening-20261129/analysis/report.md. No GS collection.
