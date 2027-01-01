#!/usr/bin/env python3
"""Makes tests/stem3/reference_v2.22.npz from the C version 2.22 of stem3 (stem3_src_2013_04_21).

The C sources use the libraries of the QSTEM repository at commit 9b56882 ("Adapt libs to Christoph's latest
changes as of version 2.22"); to build them, compile stem3.c, stemlib.c and stemutil.c as C++ together with
those libraries.  For reproducible thermal displacements, fileio_fftw3.cpp must read the seed from the
environment variable QSTEM_SEED, as in this repository, and the shadow of the first detector, which version 2.22
drew into the diffraction patterns of STEM mode (detectorCollect), is left out (environment variable
QSTEM_NO_SHADOW in the test build), as in the current stem3.  The reference is computed on one CPU thread.

usage: make_reference.py --stem3 path/to/stem3-2.22 [--work folder]
"""
import argparse
import os

import numpy as np

from run_regression import CASES, HERE, prepare, read_img, run


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stem3", required=True, help="stem3 version 2.22")
    ap.add_argument("--work", default="reference_work")
    a = ap.parse_args()
    stem3, work = os.path.abspath(a.stem3), os.path.abspath(a.work)
    prepare(work)
    ref = {}
    for name, (mode, settings, files) in CASES.items():
        d, _ = run(stem3, work, mode, "SrTiO3.cfg", name, (), {"OMP_NUM_THREADS": "1", "QSTEM_NO_SHADOW": "1"}, settings)
        for fn in files:
            ref[f"{name}/{fn}"] = read_img(os.path.join(d, fn))
    np.savez_compressed(os.path.join(HERE, "reference_v2.22.npz"), **ref)
    print(f"{len(ref)} reference images written")


if __name__ == "__main__":
    main()
