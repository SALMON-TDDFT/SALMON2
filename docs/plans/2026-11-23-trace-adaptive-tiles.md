# FFT tiles adapt to an explicit scratch ceiling

Preserve default FFT, automatic0 and selected OMP worker count. Under a positive
ceiling, reserve each worker's G*source accumulator then choose the largest tile
up to128 that fits density/probe buffers. If even one pair cannot fit with all
workers, reject. Do not reduce response rank, channels or workers. Integer quota
arithmetic avoids overflow.0 and generous budgets keep the previous128 tiling.
Log min/max actual tile width alongside scratch usage. Test forced3 and1 widths
and one byte below the minimum, independent trace oracle and1/4OMP, then full
Si8MPI under1MiB versus prior automatic implementation. Compare numerical
agreement, memory and runtime; tighter tiles may cost performance.
Use mandatory source/all-object audits, on/off builds and regression.
