# LDA-W parameterized PBE0 implementation plan

**Goal:** Run small Si through LDA GS, optical/finite-q screening, parameter
fitting, corrected-PBE0 GS and short fixed-parameter real-space RT.

**Architecture:** Export a versioned parameter record only after successful
static LDA/LSDA W construction. Read it explicitly in the native CPU PBE0 route.
Combine the existing full-range and short-range exchange operators and their
semilocal complements with identical coefficients; encode parameters in GS/RT
functional metadata. Existing input defaults leave all old routes unchanged.

**Tech stack:** Fortran, Libxc, existing MPI/FFT exchange and Sternheimer paths.

1. Add a pure scalar screening model, bounded one-dimensional mu fit,
   finite-input validation and versioned record I/O in `src/xc/rsh_parameters.f90`.
   Test synthetic fits, malformed files, NaN/Inf and exchange limiting cases.
2. Add `hsex_rsh_file` (opt-in export) and `pbe0_rsh_file` (opt-in import) to
   the functional namelist, defaults, broadcasts, variable log and checks.
   Restrict the initial calculation to the validated native fixed-ion CPU route.
3. Export from `hsex_screen_driver` after successful optical and finite-q W
   checks. Use the isotropic optical dielectric value for alpha and fit finite-q
   heads; record this scalar effective-model choice and fit residual.
4. Extend `exx_k_exchange`, `exx_native`, `hybrid_semilocal`, `salmon_xc` and
   `exx_functional` metadata together. Check alpha=0.25 PBE0 identity and
   semilocal energy derivatives. Reject a nonpositive combined sampled kernel;
   do not conceal finite-cell cutoff problems with a parameter substitution.
5. Run mandatory source audit, build with checks retained, audit all linked
   objects, then unit/regression tests. Keep validated production binaries intact.
6. In a separate temporary Si directory run LDA Nr=8^3, Nk=Nq=2^3 (8 MPI),
   export alpha/mu, run corrected-PBE0 GS, and a short RT with the same record.
   Report fit quality, SCF/RT completion, finite values and provenance. This pilot
   is not an exciton convergence test. Store reports without GS fields in calc2026.

## Pilot additions

- The user requested learned ACE and symmetry enabled. Use explicit Hermitian
  exchange-pair symmetry to retain eight ranks on the eight-point test mesh;
  crystal irreducible-k reduction remains out of scope for this first mode.
- Coarse shifted primitive Si produced a strongly anisotropic optical tensor.
  The default isotropic check correctly rejected it. Add explicit `trace`
  scalarization, preserve the complete tensor in the record, and report the
  coarse inverse-head fit residual. Do not silently relax isotropy checks.
- GS-to-RT metadata now permits omission only of verified zero-occupation GS
  bands; compare the entire original occupation payload before using its prefix.

## Completed validation

- Synthetic mu recovery, parameter I/O, NaN/Infinity and truncated-file rejection,
  isotropic-default rejection and explicit tensor-trace selection: passed.
- PBE0 identity and semilocal density/gradient energy derivatives (both spin
  layouts including fixed-core density): passed.
- Source and all linked-application-object prohibition audits: passed.
- GNU CPU/MPI build and 18 selected CTest cases: passed. Fujitsu compilation
  was not available in this Mac test.
- Si LDA W export: alpha=0.036381658035, mu=0.48058566886 bohr^-1,
  absolute inverse-head RMS=0.039353351262 (unconverged coarse-mesh fit).
- RSH GS with eight states converged; RT reads only four occupied states.
- Ordinary and learned ACE, each 8 MPI, completed 2048 steps (0.9908 fs).
  Relative maximum current difference=3.28e-5; maximum energy difference=7.11e-14 Ha.
- Pair reuse versus reference current relative difference=7.51e-9 on 64 steps.
- Changed mu and nonzero omitted-band occupations rejected before propagation.

The versioned literature table lookup and coordinate-orbit symmetry were subsequently
validated; see the Si literature comparison and parameter-library plans.
Spin-polarized export, Fujitsu capacity/performance and material convergence
remain separate work.
