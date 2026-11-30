# Nonorthogonal CPU stencil

`zstencil_nonorthogonal` keeps the existing two-pass finite-difference operator,
including mixed derivatives and the k+A term. In the OpenMP host build, each
x row and its periodic halo are gathered once into a contiguous local buffer.
The inner x loops then use OpenMP SIMD; orbital/k-point parallelism stays in
the calling Hamiltonian routine. There is no shared mutable scratch cache or
new MPI communication. The scalar build without OpenMP and the OpenACC path
retain their original executable kernel bodies.

Numerical tests cover the periodic Fourier symbol, an independently accumulated
mixed-derivative convolution, nonzero k+A, small wrapped grids, shifted lower
bounds, padded array extents, and concurrent outer OpenMP calls. IEEE output
checks use scalar inquiries. The test links the actual stencil module after
source and all-object forbidden-eigensolver audits.

Run the numerical check with an existing GNU/Unix Makefiles build:

```sh
python3 testsuites/hsex/test_nonorthogonal_stencil.py --build /path/to/build --threads 4
python3 testsuites/hsex/test_nonorthogonal_stencil.py --build /path/to/build --no-openmp
```

The optional `--reference-source` argument takes a preserved, unmodified
`src/common/stencil.f90`. `--benchmark` alternates the archived and current
kernel with identical flags and reports nine-sample medians/ranges at 12³,
24³ and 40³. `--require-speedup` is an opt-in local performance acceptance
criterion, not a timing assertion in routine CI. `--threads` also exercises
concurrent outer workers in the numerical check; the kernel microbenchmark
itself uses a single calling thread.

On Apple M5 Pro/GNU with -O2, the final microbenchmark gave 1.35–1.36x speedup.
An independent 24-step Nk8³ LiF TB-mBJ+W[LDA] test with 8 MPI x 1 OpenMP,
alternating three old/new pairs, gave iteration medians 12.697/10.613 s and
stencil medians 6.7109/4.8495 s. All three current arrays and final wavefunctions
were bitwise equal. Existing production jobs continued during measurement, so
these are shared-machine measurements, not isolated strong-scaling results.
The preprocessed final OpenMP kernel matches the one used for the RT test;
the final scalar/OpenACC bodies match the archived originals. GPU execution
and Fujitsu compilation/performance were not tested here.

The running and queued calculations keep their existing validated executable.
This source change does not replace their fixed binaries.
