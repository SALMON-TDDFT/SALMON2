# Optional exact finite-grid FFT trace contraction

User authorized next profiling candidate. Preserve BLAS default; add FFT option
for full pair-MPI frozen W and explicit per-rank scratch allowance, default0.
Compute pair densities conj(L)*R in128-pair tiles, unnormalized FFTW BACKWARD,
select integer G+fold slots, contract conjugate N with original coefficient
leading dimension. No response rank, channel or physical approximation change.

Outer OMP over tiles; serial FFT planning/destruction; disjoint per-thread
plans/rho/probe/accumulator buffers. BLAS scopes avoid nested threading and
restore caller settings; sequential OpenBLAS selects one FFT worker to avoid
unsafe concurrent calls. Reject nested entry, insufficient allowance, invalid
shape/grid/finite inputs and failed/nonfinite transform/contraction. Budget
covers explicit complex scratch buffers; FFTW internal memory/metadata excluded.
No hidden positive machine default; all requested workers must fit the budget.

Validate complex rectangular/direct density oracle, non-power-two mesh, folded
negative G, strided output, NaN/Inf/overflow/empty and resource rejection,1/4OMP.
Compare representative14/64/128G trace work with8MPIx1OMP and2MPIx4OMP. Connect
FFT to full-W pair path; compare static and pumped W versus BLAS in MPI tests.
RealSi Nr8^3 Nk=Nq2^3,4fs,8MPIx1OMP allW/current/time/RSS comparison. Retain
BLAS default unless evidence supports a general crossover (none assumed).
Audit all sources/objects before builds/link/use; on/off builds and regression.
No GS collection or remote production changes.

User amendment: FFT is the default for usual many-G work, BLAS an explicit
option. Default scratch0 now means dimension-sized automatic allocation, with
a positive value enforcing a user ceiling. Support the legacy full-W layout
as well as pairs; ordinary calculations without full frozen W ignore this
backend field. Validate default input (no added fields) against previous BLAS
and positive-ceiling FFT results, plus legacy/default-auto MPI comparisons.
