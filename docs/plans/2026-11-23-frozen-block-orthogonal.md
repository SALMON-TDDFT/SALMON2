# Block orthogonalization of frozen-response expansion

User authorized block BLAS optimization of measured orthogonalization hotspot.
Use32-column chunks: project twice against existing Q using ZGEMM, then MGS2
against newly accepted block columns. When in-block subtraction halves the
post-old-Q projection norm, apply two full-Q BLAS vector projections (DGKS
cleanup), addressing nested near dependencies. Release partially allocated
scratch before finite-checked scalar allocation fallback. Preserve input order and1e-13 relative
rank threshold, finite checks and original response error certificates.
Pair new-vector expansion and source seeds use blocks. Legacy expansion and
preconditioner callbacks retain scalar MGS2. Allocation failure falls back to
scalar MGS2. Test zero/duplicate/nearly dependent columns across chunk boundaries,
span, orthogonality, capacity and NaN rejection. Compare same Si8MPI against
immutable prior source-k reuse executable: all updated W/current,time,RSS.
Audit source/objects for all builds; no remote changes or GS collection.
