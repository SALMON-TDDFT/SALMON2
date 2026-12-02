# Si E1 test using literature RSH parameters

Requested: use the published Si parameters to calculate linear response and
locate E1. The user changed the requested Nk=16³ to Nk=8³ on 2026-12-02 and
explicitly selected this Mac. No Nk=16³ calculation was started.

Parameters: Skone, Govoni and Galli, PRB 93, 235106 (2016), Table I,
erfc-fit column. epsilon_infinity=11.76, alpha_LR=1/11.76=0.08503401360544217,
mu=0.64 bohr^-1, beta_SR=0.25. These are range-separated hybrid parameters,
not HSE-only omega values. Use the pinned literature input format so the
source is not mislabeled as an internally computed LDA W fit.

Calculation: primitive Si, Nr=12³, shifted Nk=8³; GS has 8 states, RT 4 occupied
states. Native CPU k-only MPI, 16 ranks × 1 OMP. Hermitian exchange-pair reuse
is on. Learned ACE in RT uses the validated 3-teacher/4-step interval; it is
not a crystal irreducible-k reduction. FFT row block=1 limits work-buffer RAM.

RT: transverse z impulse A=1e-5 a.u., dt=0.02 a.u., nt=40960,
T=19.8155004 fs. Use SALMON's own cubic window and response output, energy
sampling 0.00025 Ha, 1200 samples. The finite time window has a characteristic
resolution h/T≈0.209 eV; fine energy sampling does not improve that resolution.
Keep raw Im epsilon signs. List positive local maxima in 2.5–4.5 eV, inspect
the full 1–6 eV Re/Im curves and shorter common windows before assigning E1.
Do not identify a maximum solely by proximity to the experimental E1 value.

Mandatory source and linked-object audits passed for the immutable executable.
New record-reader tests cover all 23 saved CSV rows, including absent fitted
columns. Existing W-record and semilocal derivative tests also pass (3/3).

A two-SCF benchmark at these dimensions took 11.45 s wall time and verified
source/parameter selection. It was intentionally unconverged, wrote no GS
restart, and is not used for RT. A fresh full GS is running in a separate
stage. Actual early GS RSS summed over 16 ranks was 3.799 GiB and CPU use was
1543.1% (96.4% of the selected 16 cores).

Runtime directory: `/private/tmp/si-rsh-skone-k8-20261202-tcho8982`.
New launchd label: `jp.qst.salmon.si-rsh-skone-k8-20261202-tcho8982`.
Interactive, RunAtLoad once, KeepAlive false. The script verifies the executable
SHA256, requires converged GS and complete RT, then saves raw peak candidates.
No existing job or binary was replaced. GS fields and W kernels stay in scratch.
E1 is not known until enough of the RT response is available.


## User clarification: coordinate-orbit symmetry

The user clarified that symmetry should reduce the number of representative
r-prime coordinates, not select Hermitian upper pairs. The previous pair RT
was stopped and all its MPI ranks were verified gone. Use the existing
`orbits` path, with `yn_symmetry='yyn'` and identity plus x/y interchange,
which preserve the z field. Expected coordinate representatives: 936/1728;
expected k representatives: 288/512. Scalar nonorthogonal-cell phase/permutation
handling was corrected and tested against full-k action (absolute 2.17e-18);
seven related unit/regression cases pass. RSH input guards now admit this
validated symmetry path and empty GS bands.

Current runtime: `/private/tmp/si-rsh-skone-k8-orbits-20261202-6lx8d7nu`.
The predecessor directory and its failure/stopped attempts are retained.
The current immutable executable and script do not modify the previous job.

## User change: Nk=4 cubed and HSE06 comparison

The Nk=8 coordinate-orbit run was stopped at the user's request; a subsequent
process check found no surviving SALMON ranks. Its partial spectrum is not a
completed result. The replacement compares literature Si RSH with ordinary
HSE06 at Nr=12 cubed, Nk=4 cubed, each 8 MPI x 1 OMP, learned ACE exact/teacher
interval 16 (three teaching states; derived initial warmup 80 steps).
The coordinate-orbit path uses 936/1728 real-space representatives and 40/64
k representatives. Both inputs use contiguous FFT layout and occupied-only RT;
GS includes four empty bands. Each RT has dt=0.02 au, 40960 steps, 19.8155 fs.

Both GS calculations converged. The minimum direct/indirect gaps in eV are
3.3012266803/1.7463878870 for literature RSH and
3.6039198768/1.9483939206 for ordinary HSE06 (omega=0.11 inverse bohr).
These are GS gaps, not assigned E1 peaks. RSH and HSE06 change both the GS
band structure and the exchange kernel.

Runtime: `/private/tmp/si-rsh-hse06-k4-20261202-7pycxb5w`.
Results record: canonical `calc2026/si-rsh-hse06-k4-20261202`.
RT remains in progress. A separate native-shell completion watcher, launched
once through launchd, waits for both successful exit records and runs analysis.
It prevents idle sleep only during its lifetime; it does not change system
power settings or the calculation inputs. Analysis requires native SALMON and
independent complex dielectric spectra to agree within relative 1e-9, then
saves full/75%/50% window plots and candidate maxima. The analysis is Python
postprocessing only; production propagation and exchange remain in Fortran.
GS fields and restarts are not collected. Local OneDrive files are not proof
of cloud synchronization.

The independent transform was tested on a completed old fixture: relative
native-spectrum difference 1.4336476034370506e-15. Feeding the same fixture
as both comparison models yields zero candidate-position difference and unit
height ratio. Those fixture plots are not physical comparison results.
