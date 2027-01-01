"""Images and wave functions: the QSTEM .img format (binread2D.m / binwrite2D.m) and NeXus/NXem (.nxs).

Both formats store the same header information (thickness, pixel size, parameters, comment).  Arrays are
indexed [ix, iy] as in stem3 (in the .nxs file they are stored transposed, y first, so that x is horizontal).
Every .nxs file has a NeXus default plot: the image, or the amplitude of a wave function (phase as auxiliary
signal).
"""
from __future__ import annotations

import datetime as _dt
import os
import struct
from dataclasses import dataclass, field
from typing import List

import numpy as np

from . import __version__

NXS_DATA = "/entry1/simulation/results/image1/image_2d"


@dataclass
class Image:
    data: np.ndarray                      # [ix, iy], float32 or complex64
    thickness: float = 0.0                # angstrom (or defocus)
    dx: float = 1.0                       # pixel size (A, or 1/A for diffraction patterns)
    dy: float = 1.0
    params: List[float] = field(default_factory=list)
    comment: str = ""
    file_name: str = ""

    @property
    def is_complex(self) -> bool:
        return np.iscomplexobj(self.data)

    @property
    def is_diffraction(self) -> bool:
        return "iffraction" in self.comment or "Average Array" in self.comment


# ---------------------------------------------------------------------------------------------- .img
def read_img(file_name: str) -> Image:
    with open(file_name, "rb") as f:
        hs, ps, cs, nx, ny, cf, ds, ver, t, dx, dy = struct.unpack("<iiiiiiiiddd", f.read(56))
        f.seek(hs)
        params = list(np.fromfile(f, "<f8", ps)) if ps > 0 else []
        comment = f.read(cs).decode("latin-1").rstrip("\0") if cs > 0 else ""
        dt = {(0, 4): "<f4", (0, 8): "<f8", (1, 8): "<c8", (1, 16): "<c16"}.get((cf, ds))
        if dt is None:
            dt = "<f4" if not cf else "<c8"
        data = np.fromfile(f, dt, nx * ny).reshape(nx, ny)
    data = data.astype(np.complex64 if cf else np.float32, copy=False)
    return Image(data, t, dx, dy, params, comment, file_name)


def write_img(img: Image, file_name: str) -> str:
    d = img.data
    cf = 1 if np.iscomplexobj(d) else 0
    d = d.astype("<c8" if cf else "<f4")
    comment = img.comment.encode("latin-1", "replace")
    with open(file_name, "wb") as f:
        f.write(struct.pack("<iiiiiiiiddd", 56, len(img.params), len(comment), d.shape[0], d.shape[1], cf,
                            8 if cf else 4, 1, img.thickness, img.dx, img.dy))
        if img.params:
            f.write(np.asarray(img.params, "<f8").tobytes())
        f.write(comment)
        f.write(np.ascontiguousarray(d).tobytes())
    return file_name


# ---------------------------------------------------------------------------------------------- .nxs
def _s(v):
    return v.decode() if isinstance(v, bytes) else v


def read_nxs(file_name: str) -> Image:
    import h5py
    with h5py.File(file_name, "r") as f:
        g = f[NXS_DATA] if NXS_DATA in f else _default_nxdata(f)
        if "wave_function" in g:
            data = np.asarray(g["wave_function"][()]).T.astype(np.complex64)
        else:
            sig = _s(g.attrs.get("signal", "intensity"))
            data = np.asarray(g[sig][()]).T.astype(np.float32)
        def step(name):
            if name in g and g[name].shape[0] > 1:
                v = g[name][()]
                return float(v[1] - v[0])
            return 1.0
        cfgp = "/entry1/simulation/config"
        comment = _s(f[cfgp + "/description"][()]) if cfgp + "/description" in f else ""
        params = list(f[cfgp + "/image_parameters"][()]) if cfgp + "/image_parameters" in f else []
        if not params and cfgp + "/number_of_averaged_runs" in f:
            # STEM images: the parameters of the .img format (runs, relative error, <I^2> per pixel)
            err = float(f[cfgp + "/relative_error"][()]) if cfgp + "/relative_error" in f else 0.0
            params = [float(f[cfgp + "/number_of_averaged_runs"][()]), err]
            if "intensity_squared_mean" in g:
                params += list(np.asarray(g["intensity_squared_mean"][()]).T.ravel().astype(float))
        tpath = "/entry1/simulation/results/image1/thickness"
        t = float(f[tpath][()]) if tpath in f else 0.0
        return Image(data, t, step("axis_x"), step("axis_y"), params, comment, file_name)


def _default_nxdata(f):
    g, path = f, ""
    while "default" in g.attrs:
        path += "/" + _s(g.attrs["default"])
        g = f[path]
    if _s(g.attrs.get("NX_class", "")) != "NXdata":
        raise ValueError("no NeXus default plot in the file")
    return g


def write_nxs(img: Image, file_name: str, program: str = "qstem", config_text: str = "", title: str = "",
              extra: dict = None) -> str:
    """Write an image in the same NXem layout as stem3 (libs/nexus_io.cpp)."""
    import h5py
    now = _dt.datetime.now().astimezone().isoformat(timespec="seconds")
    nx, ny = img.data.shape
    diff = img.is_diffraction
    with h5py.File(file_name, "w") as f:
        f.attrs.update({"default": "entry1", "NX_class": "NXroot", "creator": f"{program} {__version__}",
                        "file_name": os.path.basename(file_name), "file_time": now})
        e = f.create_group("entry1")
        e.attrs.update({"NX_class": "NXentry", "default": "simulation"})
        e["definition"] = "NXem"
        e["start_time"] = now
        e["end_time"] = now
        e["experiment_description"] = img.comment
        smp = e.create_group("sample")
        smp.attrs["NX_class"] = "NXsample"
        smp["is_simulation"] = True
        smp["thickness"] = img.thickness
        smp["thickness"].attrs["units"] = "angstrom"
        sim = e.create_group("simulation")
        sim.attrs.update({"NX_class": "NXem_simulation", "default": "results"})
        pg = sim.create_group("program1")
        pg.attrs["NX_class"] = "NXprogram"
        pg["program"] = program
        pg["program"].attrs["version"] = __version__
        pg["program"].attrs["url"] = "https://github.com/christophys/QSTEM"
        cg = sim.create_group("config")
        cg.attrs["NX_class"] = "NXparameters"
        cg["description"] = img.comment
        if config_text:
            cg["configuration_file"] = config_text
        if img.params:
            cg["image_parameters"] = np.asarray(img.params, float)
        for k, v in (extra or {}).items():
            cg[k] = v
        res = sim.create_group("results")
        res.attrs.update({"NX_class": "NXprocess", "default": "image1"})
        im = res.create_group("image1")
        im.attrs.update({"NX_class": "NXimage", "default": "image_2d"})
        im["imaging_mode"] = "diffraction" if diff else "image"
        im["thickness"] = img.thickness
        im["thickness"].attrs["units"] = "angstrom"
        d = im.create_group("image_2d")
        d.attrs["NX_class"] = "NXdata"
        if img.is_complex:
            w = img.data.T
            d.create_dataset("amplitude", data=np.abs(w).astype(np.float32), compression="gzip")
            d.create_dataset("phase", data=np.angle(w).astype(np.float32), compression="gzip")
            d["phase"].attrs["units"] = "rad"
            d["wave_function"] = w.astype(np.complex64)
            d.attrs["signal"] = "amplitude"
            d.attrs["auxiliary_signals"] = ["phase"]
            d["title"] = title or "Wave function"
        else:
            d.create_dataset("intensity", data=img.data.T.astype(np.float32), compression="gzip")
            d.attrs["signal"] = "intensity"
            d["title"] = title or img.comment or "Image"
        d.attrs["axes"] = ["axis_y", "axis_x"]
        d.attrs["axis_y_indices"] = 0
        d.attrs["axis_x_indices"] = 1
        xs = (np.arange(nx) - (nx // 2 if diff else 0)) * img.dx
        ys = (np.arange(ny) - (ny // 2 if diff else 0)) * img.dy
        unit = "1/angstrom" if diff else "angstrom"
        d["axis_x"] = xs
        d["axis_y"] = ys
        for a, lab in (("axis_x", "x"), ("axis_y", "y")):
            d[a].attrs["units"] = unit
            d[a].attrs["long_name"] = f"k_{lab} ({unit})" if diff else f"{lab} ({unit})"
    return file_name


def read_image(file_name: str) -> Image:
    ext = os.path.splitext(file_name)[1].lower()
    if ext in (".nxs", ".h5", ".hdf5", ".nx"):
        return read_nxs(file_name)
    return read_img(file_name)


def write_image(img: Image, file_name: str, **kw) -> str:
    """Write .nxs (default) or .img, chosen by the file ending."""
    if file_name.lower().endswith(".img"):
        return write_img(img, file_name)
    return write_nxs(img, file_name, **kw)


def list_results(folder: str):
    """Image files of a stem3 result folder (both formats), sorted."""
    if not os.path.isdir(folder):
        return []
    return sorted(f for f in os.listdir(folder) if f.lower().endswith((".img", ".nxs")))
