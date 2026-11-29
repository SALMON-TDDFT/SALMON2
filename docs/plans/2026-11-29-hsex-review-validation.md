# HSEX review follow-up: amplitude scaling and boundary weights

The requested sequence is: commit the tested Delta COHSEX/gauge changes,
resolve the small odd-current amplitude correction, then measure boundary
image weights and k-mesh absorption convergence before strong-field model
comparisons. Experimental spectral peaks are not a pass criterion here.

## Diagnostics

Keep phase geometry independent of A. Add only passive reporting of the
fraction of degenerate-image pairs, their absolute-W and squared-W weights,
and their absolute reference-exchange weights. Track the maximum observed
image attenuation; report instantaneous reference-weighted attenuation.
Initial/final summaries are automatic. A nonnegative optional input interval
controls intermediate reports, default 0 (no extra step collectives).
Reports must not alter phase selection, W, potentials, or acceptance criteria.

Test a constant interaction, for which the count/L1/Frobenius fractions are
1-(1-1/(2*b))^3 for b boxes per axis and a 2^3 mesh. Verify MPI invariance,
finite input rejection, and consistency of reporting-disabled trajectories.

## Calculations

Use A0/4 and -A0/2 in each HSEX mode and add TB-mBJ-only controls. Compare
whole residual time series, not ratios of maxima alone. Inspect automatic
TB-mBJ c (which uses |grad rho|) if the odd nonanalytic term is also present
without HSEX. A fixed-c diagnostic must match its initial GS potential.

For boundary/energy tests, keep grid, box, cutoff, q treatment, pulse, and
observation time fixed while increasing Nk. Use matched dark subtraction.
Report absorption energy and work integral separately because time-updated
TB-mBJ and W are not an automatically conserving energy functional. Do not
start the requested strong-field IPA/fixed-W/updated-W/DeltaCOHSEX campaign
until these checks support it. Principal angles can separate P into diagonal
population and off-diagonal coherence blocks relative to P0, but separating
W requires controlled response recalculations and explicit handling of H.
