# Within-snapshot source-k response-space reuse

User authorized implementation and identical Si8-MPI W/current/speed/memory
verification. Keep physical window/cadence/solver tolerances/occupied orbitals.

Pair MPI loops become source-k batch outer, q batch inner. Each rank retains
at most one source-k right space, explicitly cleared on k change and at the
end of each full frozen-W invocation. No cross-time state survives. Retain
physical right basis, H*basis, levels and norm/defect certificates. New sources
are appended and the space is expanded as required by the original bound.
Reuse projected right eigensystem/norms only while its basis is unchanged.
A one-vector H consistency check diagnoses accidental misuse; it is not proof
of an arbitrary callback's full H identity. Identity is supplied by the frozen
snapshot's ownership/lifetime. Original error certificates remain mandatory.

New hsex_frozen_reuse_mib is a per-rank retained-array budget, default0 disables.
Allocation/capacity failure skips caching. Cache hits with failed H consistency
are rejected. Budget excludes eigensolver workspace and other process memory.
No new machine-independent positive allowance. Logs report hits/stores/max bytes.

Test full and partial spaces, source extension, key/reset, off/capacity fallback,
changed H/nonfinite norms, NaN rejection and independent spectral response.
Run native/MPI regressions and on/off builds with mandatory source/object audits.
Compare immutable old/new4-fs Si8 MPI x1 OMP/BLAS, all updated W/current,
H counts, elapsed seconds and peak RSS. No GS collection/remote changes.
