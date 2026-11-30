# Nonorthogonal stencil optimization

User-authorized scope: retain the finite-difference operator, periodic indexing, nonzero k+A, outer orbital/k OpenMP decomposition, and optional accelerator paths. Do not change existing jobs or their validated executable.

1. Freeze the existing source as a benchmark reference outside the source tree. Add native Fortran tests of the periodic Fourier symbol and an independently accumulated mixed-derivative convolution, including shifted lower bounds, padded array extents, and concurrent outer workers.
2. Measure alternating old/new kernel calls with identical compiler flags, several small/large grid sizes, and scalar/outer-OpenMP runs. Establish the unchanged baseline before modification.
3. Try explicit SIMD on the inner contiguous grid loop first. Consider index/scratch changes only if measurements require them; avoid changes to derivative order or the discretization.
4. Compile and link a separate validation executable, retaining mandatory source and all-object eigensolver audits. Validate numerical agreement and short RT current/norm agreement, and measure speed without changing running jobs.
5. Keep benchmark timing assertions separate from routine numerical CI because shared-machine performance varies. Report compiler, threads, sizes, timing spread, errors, and untested accelerator/Fujitsu paths. Store measurements in canonical calc2026, no GS output fields.

## Outcome

SIMD directives alone did not improve the measured runtime. A local contiguous
x row, including the periodic halo, enabled vectorization of both passes and
yielded 1.35–1.36x in the final -O2 microbenchmark. The host optimization is
guarded by _OPENMP and !USE_OPENACC; scalar and accelerator executable bodies
are preserved. Serial/bounds/outer-OpenMP tests passed. The separate 8-MPI RT
comparison was bitwise equal in all three pairs and reduced median iteration
time by16.4%. No production binary or job was changed. Measurements and audit
records are stored under calc2026/nonorthogonal-stencil-optimization-20261130.
