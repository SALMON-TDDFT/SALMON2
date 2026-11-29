# ΔCOHSEX and incremental screening: revised implementation plan

## First milestone: full-W ΔCOHSEX

Implement an opt-in correction to the TB-mBJ reference Hamiltonian:

    ΔΣ = -s W(t) P(t) + s W0 P0 + (s/2) diag[W(t)-W0].

P is the one-spin occupied projector; spin degeneracy must not multiply the SEX action.
The initial W0 and P0 remain fixed. With W=W0 this reduces to the existing -s W0 ΔP.
With P=P0 but W≠W0 the background SEX and COH remain: this is not a zero-correction test.
A spatially uniform COH shifts all levels equally and cannot change the gap by itself.

The first implementation requires one box per grid point, since the double box average
of W cannot determine its point diagonal. Coarse-box input must fail explicitly.
Later work must compute the full-G point diagonal before box projection to remove this restriction.
The existing cutoff and Gamma-cell approximations remain; point boxes do not eliminate these errors.

The energy is a fixed-W instantaneous functional, with a time-independent reference constant.
Its derivative yields ΔΣ, and its explicit A derivative must match the exchange current.
Changing W does work; this energy is not a conserved GW energy.
COH is local and has no additional explicit current term. Include it in propagation,
projection, frozen-response Hamiltonian callbacks, energy evaluation and versioned checkpoints.

Verification: independent kernel/diagonal algebra; fixed-W recovery; nonzero background SEX;
finite differences of energy versus projector and vector potential; MPI ownership;
restart round trip; small Si fixed-W and updated-W runs with four occupied RT orbitals.
Use matched equilibrium W0 and frozen-response conventions before interpreting pump-induced ΔW.
An optical versus finite-q baseline mismatch must not be labeled band-gap renormalization.

## Subsequent milestones

1. At fixed H, A, complex frequency and window, verify the exact identity
   χ[P]-χ[P0]=χ[ΔP]. This is exact linearity in P, separate from freezing-H error.
2. Cache response spaces only within a reference epoch recording H, A, P0, W0,
   window and damping. Rebase when these change; cumulative responses under different
   resolvents do not telescope. Include reference preparation cost in timings.
   Response-cache epochs are distinct from the immutable COHSEX counterterm:
   rebasing a response cache must not reset the physical W0/P0 subtraction.
3. Separate the signed ΔP rank from the G-space Δχ rank. Low rank in P does not
   guarantee low rank in χ. Measure basis-construction cost and W matrix-element errors.
4. Apply Woodbury before box projection, in a consistent G basis. Positivity concerns
   I-sqrt(W0) Δχ sqrt(W0), not the generally non-Hermitian I-W0 Δχ.
5. Retain a finite causal time window initially. A coherent density need not possess
   a static limit, even after Hermitianization. Do not blindly extrapolate η to zero.
   Exponential dephasing is a specified averaging approximation, not automatically a
   physical collision rate; check particle count, spectrum [0,1] and degenerate blocks.
6. Validate carrier Gamma closure separately from finite-q response. The existing q2
   mode is not proof of physical excited-metal convergence. State the dielectric and
   screening-wavevector convention explicitly, including electron and hole species.
7. Physical pump-probe tests: matched fixed/updated W, density and mesh convergence,
   finite-window sensitivity and comparison with experiment. Do not require universal
   linear density scaling: Debye COH can scale as sqrt(carrier density).

No production-job changes or fixed-binary replacement are part of this milestone.
