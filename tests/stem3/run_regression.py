#!/usr/bin/env python3
"""Regression test for stem3.

Runs small STEM, TEM and CBED simulations of SrTiO3 and compares them with
results of the original stem3 2.30 (tests/stem3/reference_v2.30.npz, computed
on one CPU thread).  Also checks that
  * several CPU threads give the same result as one thread,
  * a CIF file gives the same result as the equivalent CFG file,
  * the GPU (OpenCL) gives the same result as the CPU, if a device is found.

usage: run_regression.py --stem3 path/to/stem3 [--work folder] [--opencl-cpu]
"""
import argparse
import os
import shutil
import struct
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")


def read_img(fn):
    with open(fn, "rb") as f:
        hs, ps, cs, nx, ny, cf, ds, ver, t, dx, dy = struct.unpack("iiiiiiiiddd", f.read(56))
        f.seek(hs + 8 * max(ps, 0) + max(cs, 0))
        dt = {(0, 4): np.float32, (0, 8): np.float64, (1, 8): np.complex64, (1, 16): np.complex128}[(cf, ds)]
        return np.fromfile(f, dt, nx * ny).reshape(nx, ny)


def run(stem3, work, mode, model, folder, extra=(), env=None):
    tpl = open(os.path.join(HERE, "template.qsc")).read()
    qsc = os.path.join(work, folder + ".qsc")
    with open(qsc, "w") as f:
        f.write(tpl.replace("{mode}", mode).replace("{model}", model).replace("{folder}", folder))
    shutil.rmtree(os.path.join(work, folder), ignore_errors=True)
    e = dict(os.environ, **(env or {}))
    p = subprocess.run([stem3, *extra, os.path.basename(qsc)], cwd=work, env=e, capture_output=True, text=True)
    if p.returncode != 0:
        print(p.stdout[-3000:], p.stderr[-3000:])
        raise SystemExit(f"stem3 failed for {folder} (exit {p.returncode})")
    return os.path.join(work, folder), p.stdout


def rel(a, b):
    return float(np.abs(a - b).max() / max(np.abs(b).max(), 1e-30))


def compare(name, a, b, tol, failures):
    d = rel(a, b)
    ok = d <= tol
    print(f"  {'ok  ' if ok else 'FAIL'} {name:34s} {d:.2e} (tolerance {tol:.0e})")
    if not ok:
        failures.append(name)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stem3", required=True)
    ap.add_argument("--work", default="regression_work")
    ap.add_argument("--opencl-cpu", action="store_true", help="accept OpenCL CPU devices for the GPU test")
    a = ap.parse_args()
    stem3 = os.path.abspath(a.stem3)
    work = os.path.abspath(a.work)
    os.makedirs(work, exist_ok=True)
    for f in ("SrTiO3.cfg", "SrTiO3.cif"):
        shutil.copy(os.path.join(DATA, f), work)
    ref = np.load(os.path.join(HERE, "reference_v2.30.npz"))
    failures = []
    cpu = ["--cpu", "--img"]

    print("CPU, one thread, against stem3 2.30:")
    out = {}
    for mode in ("STEM", "TEM", "CBED"):
        out[mode], _ = run(stem3, work, mode, "SrTiO3.cfg", mode.lower() + "_1t", cpu, {"OMP_NUM_THREADS": "1"})
    for key in ref.files:
        mode, fn = key.split("/")
        compare(key, read_img(os.path.join(out[mode], fn)), ref[key], 2e-5, failures)

    print("CPU, all threads, against one thread:")
    d, _ = run(stem3, work, "STEM", "SrTiO3.cfg", "stem_mt", cpu)
    for fn in ("detector1.img", "detector3.img", "detector1_0.img", "diffAvg_2_3.img"):
        compare("STEM/" + fn, read_img(os.path.join(d, fn)), read_img(os.path.join(out["STEM"], fn)), 1e-6, failures)

    print("CIF against CFG:")
    d, _ = run(stem3, work, "STEM", "SrTiO3.cif", "stem_cif", cpu)
    for fn in ("detector1.img", "detector4.img"):
        compare("STEM/" + fn, read_img(os.path.join(d, fn)), read_img(os.path.join(out["STEM"], fn)), 1e-4, failures)

    version = subprocess.run([stem3, "--version"], capture_output=True, text=True).stdout.strip()
    print(f"NeXus output ({version}):")
    d, log = run(stem3, work, "TEM", "SrTiO3.cfg", "tem_nxs", ["--cpu", "--nxs"], {"OMP_NUM_THREADS": "1"})
    if "built without HDF5" in log:
        print("  skipped: stem3 was built without HDF5")
    else:
        try:
            import h5py
        except ImportError:
            h5py = None
            print("  files written; content not checked (h5py not installed)")
        for fn in ("wave_1", "diffAvg_1"):
            path = os.path.join(d, fn + ".nxs")
            if not os.path.exists(path):
                print(f"  FAIL {fn}.nxs missing")
                failures.append(fn + ".nxs")
                continue
            if h5py is None:
                continue
            with h5py.File(path, "r") as f:
                g, p = f, ""
                while "default" in g.attrs:          # follow the NeXus default plot
                    name = g.attrs["default"]
                    p += "/" + (name.decode() if isinstance(name, bytes) else name)
                    g = f[p]
                cls = g.attrs.get("NX_class")
                cls = cls.decode() if isinstance(cls, bytes) else cls
                key = "wave_function" if fn.startswith("wave") else "intensity"
                if cls != "NXdata" or key not in g:
                    print(f"  FAIL {fn}.nxs: no default NXdata plot with {key}")
                    failures.append(fn + ".nxs")
                    continue
                compare(f"TEM/{fn}.nxs (default plot {p})", g[key][()].T, read_img(os.path.join(out["TEM"], fn + ".img")),
                        1e-6, failures)

    gpu = ["--gpu", "--img"] + (["--opencl-cpu"] if a.opencl_cpu else [])
    probe = subprocess.run([stem3, "--list-devices"], capture_output=True, text=True).stdout
    has_gpu = "without OpenCL" not in probe and (("GPU)" in probe) or (a.opencl_cpu and "platform" in probe))
    if has_gpu:
        print("GPU (OpenCL) against CPU:")
        for mode, files in (("STEM", ("detector1.img", "detector2.img", "detector4_0.img", "diffAvg_4_1.img")),
                            ("TEM", ("wave_0.img", "wave_1.img", "diffAvg_1.img")),
                            ("CBED", ("diff_0.img", "diff_2.img"))):
            d, log = run(stem3, work, mode, "SrTiO3.cfg", mode.lower() + "_gpu", gpu)
            for fn in files:
                compare(f"{mode}/{fn}", read_img(os.path.join(d, fn)), read_img(os.path.join(out[mode], fn)), 2e-5,
                        failures)
    else:
        print("GPU test skipped (no OpenCL GPU found)")

    if failures:
        print(f"{len(failures)} comparison(s) failed")
        return 1
    print("all comparisons passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
