# Small Si LDA-W → RSH GS → RT smoke test

For the adopted **literature-parameter** option and completed Nr=12³/Nk=4³
comparison with ordinary HSE06, use [literature_k4](literature_k4/README.md).
The full 23-material parameter catalogue is
[here](../rsh_parameters/skone2016/README.md). The inputs below exercise the
separate calculated LDA-W route.

Inputs use Nr=8³, Nk=Nq=2³, eight k-only MPI ranks and one OpenMP thread.
They deliberately use explicit tensor-trace scalarization on the coarse shifted
k mesh. They are execution tests, not converged screening or optical spectra.
Both GS inputs contain eight states (four empty); RT propagates only four.

Use a newly audited HSE-enabled CPU/MPI build with Libxc and FFTW exchange support.
Before building, run the mandatory source checker. After linking, inspect every
application object with the same checker's `--object-tree` option, preserve the
audit and record the executable SHA256. On subsequent execution verify that
recorded hash; do not repeat source/object audits at production-job startup.

Create a separate scratch directory with `gs-lda`, `gs-rsh`, `rt-exact` and
`rt-learned` subdirectories. Copy `samples/exercise_04_bulkSi_gs/Si_rps.dat` to
the scratch root and place the four supplied inputs in the corresponding
subdirectories as `input.inp`. Keep an immutable, audited executable at the
scratch root as `salmon` and its checksum record there. In each subdirectory:

```sh
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  mpiexec -n 8 ../salmon < input.inp > output.log 2>&1
```

Run GS-LDA first and require `#GS converged`, `HSEX_INTERNAL_GS_W_PASS` and
`HSEX_RSH alpha_LR/mu/rms/qmin/qmax/samples`. Preserve its parameter record.
Then run GS-RSH and require convergence. Finally run both RT inputs and require
`end SALMON`, 64 finite current rows and 65 finite energy rows. The learned run
must contain both `FACTOR_HISTORY learned: T` and predicted steps marked `T`.
Its requested exchange algorithm must select `scalar_pair`.

Compare all three current components, norm, and post-kick energy drift against
ordinary ACE. This short 0.031 fs test exercises the learning switch; changing
both inputs to `nt=2048` gives about 0.991 fs for a longer stability test.
Alpha and mu must be identical in GS and RT. Deliberately changing mu must cause
GS-metadata rejection; a nonzero occupation in any omitted GS band must also
be rejected. Existing records must not be overwritten.

The parameter calculation and application execute inside SALMON in Fortran.
No external Python screening/control program is used. Keep GS fields in scratch;
store only inputs, logs, scalar parameter records and RT comparisons with results.
