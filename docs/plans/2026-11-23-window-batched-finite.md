# Batched scalar-IEEE checks for the finite-window matrix

User authorized next low-risk optimization. Keep window formula, quadrature,
tails, thresholds, all-element finite rejection and collective solver guards.
Private arithmetic kernel assumes checked inputs/range; scalar public wrapper
checks its own delta/product and result. Matrix wrapper scans input vectors,
checks rounded extrema of all left-right differences and area multiplication
range, computes the batch, then checks every output via scalar-IEEE helpers.
NaN/Inf/range rejection happens before batch; no partial output on preflight
failure. Empty input remains successful. No array-valued IEEE predicates.

Test scalar/matrix parity, Gaussian transition/tail/extreme values, every input
position NaN/Inf, difference/product overflow, empty/malformed dimensions and
OMP1/4. Compare sameSi8MPI W/current, speed and RSS against immutable target-k
reuse version. Audit source/objects before builds/link/use; verify on/off builds
and native/MPI regression. No GS collection or remote changes.
