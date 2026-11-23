# Exact frozen-response contraction optimization

Keep user-selected window/cadence, solver tolerance, DC allowance and every
response/positivity/reciprocity guard fixed. Do not introduce approximation,
empty RT states or cross-time Hamiltonian reuse.

1. Source contraction L C R: omit only exactly zero rows/columns of C from the
BLAS operands. Never threshold tiny coefficients. Keep the original full-source
norms and error certificates. Validate computed L/R factors once per iteration.
Choose product association by operation count; dense source remains supported.
2. Probe traces: evaluate N=L^H diag(vertex) R, then trace=vec(N)^H vec(C_s).
Use BLAS for all source/channel contractions, avoiding transposed matrix
products/reductions. Batch probes with one reused weighted-basis/overlap buffer.
The MPI transport contains the same number of complex response entries; unpack
source/channel/probe order on root without retaining a duplicate response block.
3. Verify complex rectangular factors, independent grid-space traces, empty
spaces, noncontiguous output, IEEE/shape rejection and an isolated tiny source
coefficient through the full response solver. Run native/MPI regressions and
HSE-on/off builds with all mandatory eigensolver audits.
4. Compare immutable DC baseline and new executable sequentially at8 MPI x1
OMP/BLAS on the same4 fs Si case. Check every updated W and the full current.
Retain only measured speed improvements with roundoff-scale differences.
No fixed positive memory budget/default cadence, no remote changes or GS data
collection. Results belong in canonical calc2026, not the code checkout.

Completed validation: sequential identical8-MPI small-Si4-fs runs, four W
updates each. DC baseline27.285657 ->25.37896225 s/update,1.07513x or6.99%
less time; every paired step is faster. Maximum relative W difference1.02e-14,
current relative L2 difference2.67e-15. Maximum observed rank RSS1323.78 ->
1309.33 MiB; the configured DC budget remains64 MiB and actual cached DC
workspace8.04494 MiB. New complex/rectangular/strided/empty/tiny-source/IEEE
native tests pass, as do registered Accelerate screening/MPI tests (127.77 s),
HSE-on/off builds, source/application-object audits and read-only quality review.
Fujitsu compilation was not performed locally. Canonical result record:
calc2026/si-w-contract-fast-20261123. No commit requested in this task.
