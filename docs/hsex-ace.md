# Low-rank (ACE) screened exchange for TD-HSEX

`hsex_sex_mode` (namelist `&functional`, default `'box'`) selects how the screened-exchange
operator acts on the vectors generated inside the Taylor propagator.

* `'box'` – exact real-space box convolution `Σψ = -[W∘(γ - γ_ref)]ψ` (previous behaviour).
* `'ace'` – adaptively compressed exchange. At every HSEX stage the exact box operator is
  applied once to the span orbitals, and two Cholesky factors are built per k point:

  * full term   `Σ_full = -W∘γ`      (negative semidefinite, Schur product theorem) → `-X X^H`
  * reference   `Σ_ref  = +W∘γ_ref`  (positive semidefinite)                       → `+Y Y^H`

  The Taylor action is then `-X(X^H ψ) + Y(Y^H ψ)` (+ COH potential in COHSEX mode).
  The two terms are factorized separately because the total `Σ_full + Σ_ref` is indefinite and
  vanishes at `t = 0`.

## Span and exactness

The factors are built on the *incoming* orbitals of the step (the predictor–corrector restarts
from them), so the ACE action is exact (round-off) on those orbitals. Taylor vectors `H^n ψ`
outside the span carry an error `O(dt^2)·||Σ||·||Q Hψ||` per step, i.e. `O(dt)` globally.
Energy, current and all non-Taylor callers (e.g. frozen snapshot probes) still use the exact
box operator. A failed Cholesky (status ≠ 0 on any rank) prints `HSEX_ACE_FALLBACK` and the step
uses the box operator.

Restrictions: `kli_mode='hsex'`, spin unpolarized, `theory='tddft_pulse'|'tddft_response'`.

## Tests

`ctest -L hsex` (requires an MPI Fortran compiler, e.g. `-DCMAKE_Fortran_COMPILER=mpif90`):

| test | check |
|------|-------|
| `hsex_ace_action` | ZERO at reference state, SPAN and INCOMING exactness (1e-11), 1 and 2 ranks |
| `hsex_ace_action_coarse` | same with `--boxes 2` |
| `hsex_ace_action_cohsex` | same with an updated W (`hsex_replace_w`) in COHSEX mode |

Observed: SPAN 2–5e-15, INCOMING 2–6e-15, ZERO exactly 0; OFFSPAN 0.5–1.0 (reported only).

RT check (internal Si, 8^3 grid, 2^3 k, frozen W, Acos2 E=0.01, 20 a.u., middlepoint PC):
relative current difference box vs ACE 7.0e-7 at dt=0.05 and 3.5e-7 at dt=0.025 (first order in
dt as expected), compared with a box-mode dt-discretization difference of 1.2e-5.

## Next steps

* Reuse/predict factors with the HSE learned-ACE machinery (`exx_factor_history`) to skip stage
  rebuilds — required for a speedup, since building ACE costs one extra backward pass.
* Optional Krylov-augmented span (`[ψ, Hψ]`) to remove the off-span Taylor error.
