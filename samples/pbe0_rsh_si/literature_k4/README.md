# Si literature RSH and ordinary HSE06 comparison

These are the inputs used in the completed Nr=12³/Nk=4³, 40960-step (19.8155 fs)
comparison, each 8 MPI x 1 OMP. Only the literature record filename is made
explicit. The shifted k mesh and identity/x-y-interchange subgroup preserve
the z impulse. This is not a converged spectrum or a universal teacher interval.

Use a separately audited HSE-enabled CPU/MPI executable with Libxc and FFTW.
Record its SHA256; verify the recorded hash before reuse. Keep GS states in
scratch. Create a scratch root with `rsh-gs`, `rsh-rt`, `hse06-gs`, `hse06-rt`.
Copy `samples/exercise_04_bulkSi_gs/Si_rps.dat` and
`samples/rsh_parameters/skone2016/Si-erfc-fit.rsh` to that root.
Copy the four inputs into their respective directories as `input.inp` and copy
this `sym.dat` into **all four directories**. Put the audited executable in
the root as `salmon`. In each directory run:

```sh
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
 mpiexec -n 8 --bind-to none ../salmon < input.inp > output.log 2>&1
```

Run each GS before its corresponding RT. Require `#GS converged` and
`end SALMON`. GS contains four occupied and four empty states; RT propagates
only the four occupied states. Native metadata checks preserve the zero-occupied
omitted-band requirement and identical alpha/mu in GS and RT.

`exx_k_algorithm='auto'` with the supplied symmetry must select the coordinate
orbit path, giving 936/1728 coordinate and 40/64 k representatives. It is not
Hermitian upper-pair reuse. RT uses learned ACE with three teaching states and
exact/teacher interval 16; check that predicted steps and teacher steps occur.
All electronic propagation and exchange are native SALMON Fortran.

The ordinary HSE06 input has omega=0.11 bohr^-1 and no RSH file. The RSH input
selects alpha_LR=1/11.76, beta_SR=0.25, mu=0.64 bohr^-1. Each GS must use its own
restart; do not exchange restarts or modify parameters only in RT.

The completed run gave minimum direct gaps 3.301227 eV (RSH) and 3.603920 eV
(HSE06), with first major spectral maxima 3.102839/3.371841 eV and heights
62.0498/76.3413. All use the same SALMON cubic window. Resolution h/T is about
0.209 eV. The scalar symmetry action was independently checked against full k;
the Fourier transform agrees with native response to relative 1.2e-15 or better.
These are regression/reference numbers, not Nk convergence or an experimental
E1 assignment.

For visual comparison only, shifting RSH by the direct-gap difference
+0.302693 eV gives a first major peak at 3.405532 eV; amplitudes stay unchanged.
This operation is postprocessing and is not a scissor term in GS/RT, a
recomputed dielectric response, or a fit of alpha/mu to experiment.
