# Frozen W: block-diagonal Sternheimer part (`hsex_frozen_method='sternheimer'`)

The frozen static response solves, for each q and source k (target k+q),

    z X - H_t X + X H_s = f (V P_s - P_t V),   V = exp(i(q+G).r),

with the snapshot Hamiltonian and the propagated occupied projector P. With
H = [[A, B], [B^H, D]] in P (+) Q, B = PHQ is the instantaneous interband coherence.

`hsex_frozen_method='sternheimer'` replaces H by H~ = PHP + QHQ (B = 0). Then

    X = sum_a x_a phi_sa^H + sum_b phi_tb y_b^H,
    (Q_t H_t Q_t - (e_sa + z))   x_a = -f Q_t V   phi_sa,
    (Q_s H_s Q_s - (e_tb - z^*)) y_b = -f Q_s V^H phi_tb,

with Ritz-rotated occupied orbitals phi and levels e. No unoccupied states are used. Every
system is solved by multi-shift Lanczos/MINRES (full reorthogonalization) so all eta shifts
and the exact static z = 0 value share one Krylov space; the systems are indefinite for
excited snapshots, hence MINRES rather than CG.

For stationary orbitals (B = 0) this is the frozen solution. The coherent part (the Q-Q block
of X, first order in B) needs pairs of complement states and is not included; it is what
makes the full frozen Krylov space saturate the grid.

Si 8^3 (2^3 boxes, 2^3 k/q, 2 ranks, legacy root path):

| snapshot | krylov | sternheimer | |W_kry - W_St|/|W| | |W - W_GS|/|W| |
|---|---|---|---|---|
| ground state (step 1) | 674 s | 82 s | 1.3e-8 | – |
| Acos2 E=0.003, t=2 a.u. (coupling ||QHP||/||HP|| = 7.5e-3) | 111 s (pairs, cached) | 83 s | 2.0e-2 | krylov 2.0e-2, St 4.4e-5 |

Eta-extrapolation errors: Sternheimer 1e-5..2e-4 at both snapshots; krylov 4e-2..1e-1 at the
excited one. The excitation change of W at this snapshot is dominated by the coherent term,
which is also the poorly eta-converged part.

Restrictions: `hsex_frozen_parallel='legacy'`, no window, no optical head, no q2 head.
Diagnostics: `HSEX_FROZEN_STERNHEIMER_PAIR q/k/actions/coupling/residual/eta_gap`
(`eta_gap`: relative distance between the smallest-eta and the exact static value).
Test: `frozen_sternheimer` (dense H~ Sylvester reference, strongly non-stationary occupied set).
