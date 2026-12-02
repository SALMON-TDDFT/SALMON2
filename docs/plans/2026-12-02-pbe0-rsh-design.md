# Material-dependent range separation on the PBE0 route

Status: LDA-W export and native PBE0 record import implemented; small-Si GS and approximately 1 fs RT pilot verified.
Explicit pinned literature-file selection is supported and tested against all 23 CSV rows.

## Requested behavior

Use explicitly selected literature parameters when available. Otherwise run the
existing GS screening calculation to determine parameters for the actual cell.
The reference for calculated W is always LDA or LSDA: LDA for a spin-unpolarized
reference, LSDA for a spin-polarized reference. This screening reference is
separate from the corrected-PBE0 GS and RT functional.
Use the resulting parameters in a subsequent corrected GS calculation and its
RT calculation. Keep parameters fixed during RT in this first implementation.

The user requested this fallback on 2026-12-02. Existing production calculations
and validated executables must remain unchanged.
The user clarified on the same date that LDA/LSDA is the standard W reference;
TB-mBJ, KLI-SIC, and hybrid references are not automatic alternatives.

## Functional and notation

Let beta=0.25 be the short-range Fock fraction, alpha the long-range fraction,
and mu the inverse length in bohr^-1. The continuum exchange kernel is

    [beta erfc(mu r) + alpha erf(mu r)] / r.

On the PBE0 route the correction to its energy is

    (alpha-beta) [E_x^HF,LR(mu) - E_x^PBE,LR(mu)].

Apply the same correction to the functional derivative. Changing only the
nonlocal Fock kernel would leave the semilocal exchange compensation incorrect.
GS, RT, energy, nonlocal current, and restart metadata must use the same
parameters and finite-cell kernel convention. Alpha=beta must recover PBE0.

## Parameter sources

The adjacent CSV transcribes Table I of Skone, Govoni and Galli,
Physical Review B 93, 235106 (2016), arXiv:1605.02812v2, PDF page 5:
https://arxiv.org/abs/1605.02812v2
https://doi.org/10.1103/PhysRevB.93.235106

The four mu columns are alternative prescriptions, not interchangeable fits.
Missing fitted values remain missing. These are range-separated hybrid
parameters with nonzero long-range exchange, not material-specific HSE omega
values. The dielectric constants are calculated electronic values, not a table
of experimental static dielectric constants.

Require explicit material/phase selection and record the chosen mu column.
Do not infer a phase from the chemical formula. In particular, the H2O entry
does not provide a validated parameter set for arbitrary liquid-water or
amorphous configurations. Such configurations use the calculated-W route.

Related motivation: Nagai, Iwase and Shinagawa, arXiv:2611.35958v1:
https://arxiv.org/abs/2611.35958v1
Its spectral correction is a different model. Its Table 1 does not supply
material-specific alpha and mu for this RSH functional. Do not label the CSV
as data from that paper or transplant its spectral correction into Fock exchange.

## Calculated-W fallback

1. Finish an LDA or LSDA reference GS for the actual cell and magnetic state.
   Check that the selected spin/SOC layout is supported by the W driver;
   implement and validate any missing layout rather than silently changing
   the magnetic state or substituting another functional.
2. Reuse its occupied states and the existing Sternheimer calculation to obtain
   static screening including local fields. Additional explicitly propagated
   empty RT orbitals are not required by this parameterization step.
3. For a gapped isotropic system obtain alpha from the macroscopic optical
   inverse dielectric limit, not the nearest finite-q head. Fit mu using

       epsilon_inverse(Q) = alpha + (1-alpha) [1-exp(-Q^2/(4 mu^2))].

   State whether the targets are dielectric heads or diagonal microscopic
   elements. They are different data; do not mix them silently. A head-only
   fit is a scalar effective model, not a reconstruction of the full W matrix.
4. Save alpha, mu, units, target definition, fit range, fit residual, source GS
   functional, cell, sampling, cutoff, optical-limit prescription and source
   commit in a parameter record. Reject nonfinite data, inadequate sampling,
   an unidentifiable fit, or an invalid optical limit. Do not silently substitute
   tabulated values or an arbitrary mu after a failed fit.
5. Read that record in a fresh corrected-PBE0 GS calculation, then RT with the
   same alpha and mu. A second GS is necessary because the operator changed.
   This first workflow does not claim dielectric self-consistency. Do not
   recompute W from the corrected-PBE0 Hamiltonian as an automatic iteration:
   the W reference remains LDA/LSDA.

The implemented default rejects anisotropic tensors. Explicit `trace`
scalarization uses alpha=1/[trace(epsilon_M)/3], saves the original tensor, and
logs the choice; it is a scalar approximation even for a coarse sampled Si cell. Metals need a separate small-Q/Drude fitting prescription;
the insulating alpha=1/epsilon_infinity fit cannot be applied blindly.

## Integration constraints established by code inspection

- `src/io/inputoutput.f90` currently rejects PBE0 in `yn_hsex_prepare_w`.
  The chosen workflow uses a separate LDA/LSDA screening reference and does
  not require enabling a PBE0-GS-to-W pass.
- `src/gs/main_dft.f90` already invokes W construction after reference GS.
- `src/xc/hsex_screen_driver.f90` has finite-q heads and an optical tensor;
  export parameters there without gathering a full dense W on one rank.
- `exx_k_exchange` uses spherical-cutoff Coulomb for PBE0 and a different
  short-range prescription for HSE. The implementation combines these existing
  prescriptions with the functional coefficients. Negative sampled kernels are
  rejected before ACE; alpha>beta requires separate finite-cell validation.
- The initial mode rejects crystal irreducible-k symmetry. Hermitian exchange
  pair symmetry and learned-ACE Taylor RT are connected to the same kernel.
- Update or explicitly reject spatial, Wannier, accelerator, and restart paths
  that cannot yet apply the same functional. No silent use of an old kernel.
- All production parameter fitting and control belongs in Fortran/C.

## Validation gates

First verify synthetic screening fits, missing-table handling, scalar NaN/Inf
rejection, units, and parameter-record round trips. Then verify alpha=beta
PBE0 identity, short/long-range limits, the finite-cell origin convention,
semilocal compensation, energy derivatives, and nonlocal current.

Only after those checks run a small Si corrected GS and short RT. This is an
implementation test, not convergence evidence for exciton peak positions.
Audit source before builds and all application objects after linking using the
mandatory forbidden-eigensolver checker. Do not alter existing production jobs.
