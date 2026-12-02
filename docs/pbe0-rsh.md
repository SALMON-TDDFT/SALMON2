# Selectable range-separated PBE0: literature or LDA-W parameters

The adopted RSH mode is selected explicitly with `xc='pbe0'` and
`pbe0_rsh_file`. An empty filename keeps ordinary PBE0. Ordinary HSE06 is
selected separately with `xc='hse06'`, `hse_omega=0.11d0` and no RSH file.
Both literature and computed-W records use the same native GS/RT functional;
parameters stay fixed between those stages. Rigid spectral gap alignment is
postprocessing only and never changes the Hamiltonian.

For the table-parameter route, copy a selection file from the
[23-material catalogue](../samples/rsh_parameters/skone2016/README.md).
For example, use `Si-erfc-fit.rsh` in both GS and RT. The catalogue retains all
tabulated values in `parameters.csv` and ships 68 explicit available-column
selectors. Missing fitted values have no file and no implicit fallback.
The [Si reference inputs](../samples/pbe0_rsh_si/literature_k4/README.md)
enable coordinate-orbit symmetry and learned ACE interval 16, as tested in the
completed Nk=4³ comparison. Check sampling and learning accuracy per system.

Experimental native CPU, fixed-ion, unpolarized k-point path. The screening
reference is LDA/LSDA; the initial exported-parameter implementation supports
unpolarized PZ LDA only. It does not substitute TB-mBJ or hybrid screening.

## Separate reference GS, corrected GS and RT

In a converged insulating LDA GS, select:

```fortran
&functional
 xc='pz'
 yn_hsex_prepare_w='y'
 hsex_w_solver='sternheimer'
 hsex_w_qgrid=2,2,2
 hsex_w_boxes=2
 hsex_w_cutoff=1d0
 hsex_rsh_file='rsh-parameters.dat'
 hsex_rsh_scalarization='isotropic'
/
```

The numerical settings above are a small execution test, not convergence
recommendations. Use empty states for GS partial diagonalization. Sternheimer
response does not replace its complement-space solve by an explicit empty-band
sum. The exported parameters use the optical limit including local fields for
alpha, and finite-q dielectric heads including local fields to fit mu:

    alpha = 1 / [trace(epsilon_M)/3]
    inverse_head(Q) ~ 1 - (1-alpha) exp[-Q^2/(4 mu^2)].

Samples satisfy 0 < Q^2 <= 3 Q_min^2. All selected q points have equal weight;
at least two distinct radii are required. The RMS residual is absolute in
inverse dielectric head and is printed, not a claim of physical convergence.
The fit is a scalar effective model of W, not a full-matrix reconstruction.

`hsex_rsh_scalarization='isotropic'` (default) rejects a tensor differing from
its scalar trace average by more than 0.1% in any component. Explicit `'trace'`
allows that scalar approximation and records the original tensor and the
choice. This distinction matters even for a cubic material on a coarse shifted
k mesh. Neither mode infers alpha from the nearest finite-q shell. Metallic
screening, thermal populations and a tensor-valued hybrid are not supported by
this parameter-export mode.

The record is published only after W passes the existing checks. Existing
records are not overwritten. Scalar finite checks cover every tensor/sample
element; truncated/nonfinite records are rejected. The atomic-unit record
contains alpha, mu, fit residual, sampled Q range/count, optical tensor, cell,
k/q meshes and W cutoff. Retain input, executable SHA256 and source revision
alongside the record for complete provenance.

Read the record in a **new** GS calculation:

```fortran
&functional
 xc='pbe0'
 pbe0_rsh_file='../lda/rsh-parameters.dat'
 yn_hse_wannier='n'
 exx_kpoint_backend='cpu'
 exx_ace_support='occupied'
 exx_mlwf_radius=0d0
 exx_mlwf_norm_fraction=0d0
 exx_k_algorithm='auto'
/
```

Keep the same `pbe0_rsh_file` in RT. GS may contain empty states; RT reads the
occupied prefix only after verifying that all omitted occupations are zero in
both the hybrid certificate and occupation payload. Parameter changes between
GS and RT are rejected. Ordinary PBE0 defaults and its metadata format remain
compatible: reserved zero fields encode the RSH parameters only when enabled.

For RT, the supported optional acceleration is:

```fortran
&functional
 xc='pbe0'
 pbe0_rsh_file='../lda/rsh-parameters.dat'
 yn_hse_wannier='n'
 exx_ace_support='occupied'
 exx_mlwf_radius=0d0
 exx_mlwf_norm_fraction=0d0
 exx_k_algorithm='pair'
 exx_factor_mode='learned'
 exx_factor_n_teach=3
 exx_factor_exact_interval=4
/
&propagation
 propagator='hse_taylor4'
 yn_predictor_corrector='y'
/
```

The pair option uses Hermitian real-space exchange pairs; it does not reduce the
crystal k mesh. Learning is off in GS and on in this RT example. Exact teacher
and correction steps remain; alpha and mu are not learned or changed in RT.
Check current, energy, norm and teacher interval against ordinary ACE for the
application. The exact crystal-symmetry `orbits` route is also supported: enable a valid
`yn_symmetry` group and select `exx_k_algorithm='orbits'` (or `auto`, which gives
crystal reuse precedence over pairs). It reduces one real-space coordinate to
symmetry representatives before k FFTs and retains only representative k
points. Supply the same `sym.dat` in GS and RT, using only operations preserving
the applied field, grid and cell. The initial map accepts exact signed
permutations in fractional coordinates. Wannier/spatial exchange, accelerators,
MD/geometry optimization, CN and RT checkpoint restart remain unsupported.

## Exchange and finite-cell convention

Beta=0.25 remains the short-range exchange fraction. The continuum kernel is

    beta erfc(mu r)/r + alpha erf(mu r)/r.

Energy and semilocal potential are combined consistently as

    (alpha/beta) PBE0 + (1-alpha/beta) HSE(mu).

The native Fock kernel uses this same combination. Its full-range component
retains PBE0's spherical Coulomb cutoff; its short-range component retains
HSE's existing reciprocal-space prescription, including their separate finite
Q=0 values. Thus finite-cell results need Coulomb-radius/k-mesh checks; this
pilot does not establish convergence. Alpha=beta recovers the original PBE0
kernel and semilocal functional exactly. A negative sampled combined kernel
is rejected before ACE construction, not clipped. This can limit alpha>beta
with a finite cutoff; that regime requires separate kernel validation.

## Literature table records

`pbe0_rsh_file` also accepts an explicit pinned Table I selection:

```text
SALMON_RSH_LITERATURE_V1
Skone-Govoni-Galli-PRB93-235106-2016-TableI
Si
erfc-fit
END_RSH_PARAMETERS
```

This selects epsilon_infinity=11.76, alpha_LR=1/11.76 and mu=0.64 bohr^-1.
Allowed column names are `ws`, `tf`, `erfc-fit` and `tf-fit`; material and column
names are case-insensitive. An absent fitted entry is an error, not permission
to substitute a different column. All 23 rows and available/missing columns
are checked against the saved CSV in `rsh_literature` CTest. The file names the
source explicitly, and the runtime log prints it without claiming a computed
W fit or an RMS of zero. The W-export format remains distinct and unchanged.

These tabulated calculated parameters are from Skone, Govoni and Galli,
[PRB 93, 235106 (2016), Table I](https://doi.org/10.1103/PhysRevB.93.235106).
They are RSH parameters with nonzero long-range exchange, not HSE omega values.
Material and phase selection remains explicit. A molecular formula does not
validate a parameter set for arbitrary disordered structures or liquid water.
For unlisted materials use the separate LDA/LSDA-reference W route; a missing
table entry does not trigger an undocumented change of GS functional.

See [design and literature](plans/2026-12-02-pbe0-rsh-design.md) and its adjacent
Table I CSV. The distributed table copy and selector catalogue are in
`samples/rsh_parameters/skone2016/`; the native Fortran lookup pins this
versioned table. Editing only the CSV does not change runtime parameters.

## Primitive-cell crystal-orbit validation

The scalar crystal-orbit path now uses the full cell and Cartesian rotations
for Bloch phases, k permutations and cell-wrap phases, matching the existing
spinor path. The old scalar diagonal-length assumption failed a primitive FCC
C3 test. The corrected RSH orbit action agrees with full-k reference exchange
to 2.17e-18 absolute on a two-rank test with translated rotations and independent
targets. The existing orthogonal global-hybrid symmetry GS test also passes.

For the z-field Si Nk=8^3 run, retain identity and x/y interchange. This exact
subgroup gives 936 representatives out of 1728 real-space points and 288 k
representatives out of 512. This is coordinate-orbit reduction, not upper-pair
reuse. The original pair-run attempt was stopped when the user clarified the
requested algorithm; its log and GS are preserved.
