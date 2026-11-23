# Same-W target-k space and certificate reuse

User authorized prioritized target-side reuse with same-Si8-MPI validation.
Extend the bounded solver with optional left spectral space/H action/levels and
norm/defect metrics, preserving source span and original error certificate.
Append new source directions and recompute left eigensystem/metrics on growth.
Keep eigensystem and physical basis unchanged when only the other side grows.

Reserve one full-capacity slot for the existing per-source cache; remaining
full-size slots under hsex_frozen_reuse_mib form a rank-local target-k LRU pool.
No extra positive default. Less than2 slots preserves the previous right-only
behavior. Metadata allocation failure falls back to right-only. Each state is
limited to its reserved slot; track actual combined payload. Target slots live
across source batches but only inside one full-W invocation. Source cache still
resets per source batch. Cross-role unification is deferred to avoid aliasing.

Test independent spectral oracle, partial-space source growth, changed-H reject,
small/off budgets, slot eviction, empty-owner and rank-failure MPI cases. Same
Si Nr8^3 Nk=Nq2^3 boxes2^3 cutoff1Ha,4fs,8MPIx1OMP/BLAS, unchanged64MiB
allowance, Gaussian area0.125fs and1fs cadence. Compare all4W kernels/current,
time/H actions/eigensolver counts/RSS. Required source/object audits and on/off
builds, no GS collection or remote job changes.
