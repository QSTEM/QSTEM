# stem3 2.22 (C version, 21 April 2013)

The last C version of stem3 by Christoph Koch, the reference for the current stem3
(`tests/stem3/reference_v2.22.npz`, made with `tests/stem3/make_reference.py`).

It needs the libraries of this repository as of commit 9b56882 ("Adapt libs to Christoph's latest changes as
of version 2.22"): compile `stem3.c`, `stemlib.c` and `stemutil.c` as C++ together with them (in `stem3.c`, line
25 reads `else` instead of `#else`, which only matters for C++).  For the reference, the random seeds were
taken from the environment variable `QSTEM_SEED` (thermal displacements, energy spread, source size), as in the
current stem3.
