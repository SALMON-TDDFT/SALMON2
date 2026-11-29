# HSEX periodic reference gauge correction

The affine-inversion regression must fail against the earlier executable and
pass with the corrected periodic reference links. Keep existing GS/W files and
production binaries unchanged. Use a separate audited build.

Implementation:

- Cache metric nearest supercell images for each local box pair and R; average
  all distance ties. Reuse a small bank of image phases at each A.
- Apply the link to the reference counterterm, retain the A-independent
  reference-energy constant, and differentiate the same links for current.
- Share first/second image moments with projected current and frozen optical
  derivatives; use the same links for finite-shift validation.
- Preserve the zero-field reference/checkpoint representation and existing
  MPI pair distribution.

Verification:

- Native inversion regression, 1/4/8 MPI, plus skew-cell and finite-value tests.
- Energy/current and action/energy derivatives, conventional SEX and Delta
  COHSEX, including checkpoint restore.
- Existing projected/grid/lattice velocity regression tests.
- Same Si Nr=8^3, Nk=Nq=2^3, point boxes, each 8 MPI: positive/negative kicks
  and zero field for 0.25 fs, without reorthogonalization. Compare occupied
  projectors, current oddness, norms, charge, and W stationarity. Do not infer
  physical peak positions from these unconverged parameters.

No remote production jobs are changed. Do not collect GS data. Save numerical
records under the canonical calc2026 directory.
