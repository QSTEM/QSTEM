"""Export a QSTEM simulation as a Python script for abTEM.

QSTEM itself does not depend on abTEM: :func:`write_abtem_script` only writes a stand-alone script.  Running the
script needs ``abtem`` (>= 1.0), ``ase``, ``numpy`` and ``h5py``::

    pip install abtem h5py
    python my_simulation_abtem.py            # add --gpu to run on a GPU (needs cupy)

The script contains the unit cell of the model, builds the super cell (or box) and crystal tilt the same way as
stem3, and writes its results as NeXus/NXem files (.nxs, with a default plot) into the output folder, like stem3.

Conventions (QSTEM -> abTEM): C10 = defocus (QSTEM, negative = underfocus), C12/phi12 = astigmatism,
C30 = C3 (Cs), C50 = C5, higher orders a(n,m) -> C(n-1)(m); frozen phonons with sigma = sqrt(B / 8 pi^2).
"""
from __future__ import annotations

import datetime as _dt
import json
import math
import os

import numpy as np

from . import __version__
from .config import QstemConfig, write_qsc
from .structure import ELEMENTS, Structure

TEMPLATE = r'''#!/usr/bin/env python3
"""abTEM simulation exported by QSTEM {version} on {date}.

Mode: {mode}    model: {model}
Original stem3 configuration: see QSTEM_CONFIG below (run it with:  stem3 {qsc_name}).

Needs:  pip install abtem h5py     (abTEM >= 1.0; GPU: install cupy and run with --gpu)
Results are written as NeXus/NXem files (.nxs) into the folder {folder!r}.
"""
import argparse
import datetime
import math
import os

import numpy as np

import abtem
import ase
import h5py

# ------------------------------------------------------------------------------------- parameters from QSTEM
P = {params}

# unit cell: columns of CELL are the lattice vectors (angstrom); fractional coordinates, Z, B (A^2), occupancy
CELL = np.array({cell})
FRAC = np.array({frac})
Z = np.array({z}, dtype=int)
B = np.array({b})
OCC = np.array({occ})

QSTEM_CONFIG = """{qsc}"""


def rotation(tx, ty, tz):
    """Crystal tilt as in QSTEM: Mrot = Mz My Mx (angles in rad)."""
    cx, sx, cy, sy, cz, sz = math.cos(tx), math.sin(tx), math.cos(ty), math.sin(ty), math.cos(tz), math.sin(tz)
    mx = np.array([[1, 0, 0], [0, cx, -sx], [0, sx, cx]])
    my = np.array([[cy, 0, sy], [0, 1, 0], [-sy, 0, cy]])
    mz = np.array([[cz, -sz, 0], [sz, cz, 0], [0, 0, 1]])
    return mz @ my @ mx


def build_model(rng):
    """Super cell (Ncells mode) or box filled with the tilted crystal (Box mode), as stem3 does it.
    Partially occupied sites are filled at random (occupancy)."""
    mrot = rotation(*P["tilt_rad"])
    if P["box"] is None:
        n = np.array(P["ncells"])
        shifts = np.array([[i, j, k] for i in range(n[0]) for j in range(n[1]) for k in range(n[2])], float)
        frac = (FRAC[None] + shifts[:, None]).reshape(-1, 3)
        z = np.tile(Z, len(shifts)); b = np.tile(B, len(shifts)); occ = np.tile(OCC, len(shifts))
        xyz = frac @ CELL.T
        center = CELL @ (0.5 * n)
        xyz = (xyz - center) @ mrot.T + center
        corners = np.array([[i, j, k] for i in (0, n[0]) for j in (0, n[1]) for k in (0, n[2])], float) @ CELL.T
        corners = (corners - center) @ mrot.T + center
        lo = corners.min(0)
        xyz -= lo
        size = corners.max(0) - lo
    else:
        size = np.array(P["box"], float)
        m = mrot @ CELL
        minv = np.linalg.inv(m)
        corners = np.array([[i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)], float) * size
        red = corners @ minv.T
        lo = np.floor(red.min(0)).astype(int) - 1
        hi = np.ceil(red.max(0)).astype(int)
        cells = np.array([[i, j, k] for i in range(lo[0], hi[0] + 1) for j in range(lo[1], hi[1] + 1)
                          for k in range(lo[2], hi[2] + 1)], float)
        frac = (FRAC[None] + cells[:, None]).reshape(-1, 3)
        xyz = frac @ m.T
        z = np.tile(Z, len(cells)); b = np.tile(B, len(cells)); occ = np.tile(OCC, len(cells))
        keep = np.all(xyz >= 0, axis=1) & np.all(xyz <= size, axis=1)
        xyz, z, b, occ = xyz[keep], z[keep], b[keep], occ[keep]
    keep = rng.random(len(z)) < occ            # random filling of partially occupied sites
    xyz, z, b = xyz[keep], z[keep], b[keep]
    xyz[:, :2] += P["offset_xy"]               # potential offset (xOffset, yOffset)
    atoms = ase.Atoms(numbers=z, positions=xyz, cell=np.diag(size), pbc=True)
    return atoms, b


def write_nxs(file_name, data, dx, dy, thickness, comment, diffraction=False):
    """NeXus/NXem file with a default plot (the same layout as stem3's output)."""
    now = datetime.datetime.now().astimezone().isoformat(timespec="seconds")
    data = np.asarray(data)
    nx, ny = data.shape
    with h5py.File(file_name, "w") as f:
        f.attrs.update(dict(default="entry1", NX_class="NXroot", creator="abTEM " + abtem.__version__ +
                            " (script exported by QSTEM {version})", file_time=now))
        e = f.create_group("entry1"); e.attrs.update(dict(NX_class="NXentry", default="simulation"))
        e["definition"] = "NXem"; e["start_time"] = now; e["end_time"] = now; e["experiment_description"] = comment
        s = e.create_group("sample"); s.attrs["NX_class"] = "NXsample"; s["is_simulation"] = True
        s["thickness"] = thickness; s["thickness"].attrs["units"] = "angstrom"
        sim = e.create_group("simulation"); sim.attrs.update(dict(NX_class="NXem_simulation", default="results"))
        pg = sim.create_group("program1"); pg.attrs["NX_class"] = "NXprogram"
        pg["program"] = "abTEM"; pg["program"].attrs["version"] = abtem.__version__
        c = sim.create_group("config"); c.attrs["NX_class"] = "NXparameters"
        c["description"] = comment; c["configuration_file"] = QSTEM_CONFIG
        r = sim.create_group("results"); r.attrs.update(dict(NX_class="NXprocess", default="image1"))
        im = r.create_group("image1"); im.attrs.update(dict(NX_class="NXimage", default="image_2d"))
        im["thickness"] = thickness; im["thickness"].attrs["units"] = "angstrom"
        d = im.create_group("image_2d"); d.attrs["NX_class"] = "NXdata"
        if np.iscomplexobj(data):
            d.create_dataset("amplitude", data=np.abs(data.T).astype(np.float32), compression="gzip")
            d.create_dataset("phase", data=np.angle(data.T).astype(np.float32), compression="gzip")
            d["wave_function"] = data.T.astype(np.complex64)
            d.attrs["signal"] = "amplitude"; d.attrs["auxiliary_signals"] = ["phase"]
        else:
            d.create_dataset("intensity", data=data.T.astype(np.float32), compression="gzip")
            d.attrs["signal"] = "intensity"
        d["title"] = comment
        d.attrs["axes"] = ["axis_y", "axis_x"]; d.attrs["axis_y_indices"] = 0; d.attrs["axis_x_indices"] = 1
        unit = "1/angstrom" if diffraction else "angstrom"
        d["axis_x"] = (np.arange(nx) - (nx // 2 if diffraction else 0)) * dx
        d["axis_y"] = (np.arange(ny) - (ny // 2 if diffraction else 0)) * dy
        d["axis_x"].attrs["units"] = unit; d["axis_y"].attrs["units"] = unit


def aberrations():
    a = dict(P["aberrations"])
    return {{k: v for k, v in a.items() if v != 0}}


def make_potential(atoms_or_phonons):
    return abtem.Potential(atoms_or_phonons, sampling=P["sampling"], slice_thickness=P["slice_thickness"],
                           parametrization="lobato", projection="finite" if P["potential3D"] else "infinite",
                           exit_planes=P["exit_planes"], periodic=P["periodic_xy"])


def planes(potential, n):
    """Thicknesses of the n exit planes of the result (the entrance plane, thickness 0, is dropped)."""
    t = list(np.atleast_1d(potential.exit_thicknesses))
    t = [x for x in t if x > 1e-6]
    return t[-n:] if len(t) >= n else t + [P["thickness"]] * (n - len(t))


def drop_entrance(arr, potential, axis):
    """Remove the entrance plane (thickness 0), if abTEM included it."""
    t = np.atleast_1d(potential.exit_thicknesses)
    if len(t) > 1 and t[0] < 1e-6 and arr.shape[axis] == len(t):
        arr = np.take(arr, range(1, len(t)), axis=axis)
    return arr


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gpu", action="store_true", help="run on a GPU (needs cupy)")
    ap.add_argument("--seed", type=int, default=None, help="random seed (occupancies and frozen phonons)")
    args = ap.parse_args()
    if args.gpu:
        abtem.config.set({{"device": "gpu"}})
    rng = np.random.default_rng(args.seed)
    os.makedirs(P["folder"], exist_ok=True)
    atoms, b = build_model(rng)
    print(f"model: {{len(atoms)}} atoms, cell {{np.diag(atoms.cell).round(3)}} A")
    if P["tds"]:
        sigmas = {{ase.data.chemical_symbols[z]: float(np.sqrt(np.mean(b[atoms.numbers == z]) / (8 * np.pi ** 2)))
                  for z in np.unique(atoms.numbers)}}
        model = abtem.FrozenPhonons(atoms, num_configs=P["tds_runs"], sigmas=sigmas, seed=args.seed)
    else:
        model = atoms
    potential = make_potential(model)
    energy = P["high_voltage_kV"] * 1e3
    dz = P["slice_thickness"]

    if P["mode"] == "STEM":
        probe = abtem.Probe(energy=energy, semiangle_cutoff=P["alpha_mrad"], **aberrations())
        probe.grid.match(potential)
        scan = abtem.GridScan(start=P["scan_start"], end=P["scan_end"], gpts=P["scan_pixels"], endpoint=False,
                              potential=potential)
        max_angle = min(probe.cutoff_angles)            # stem3 also ignores angles beyond the simulated range
        detectors = [abtem.AnnularDetector(inner=min(d[0], max_angle), outer=min(d[1], max_angle),
                                           offset=(d[2], d[3])) for d in P["detectors"]]
        measurements = probe.scan(potential, scan=scan, detectors=detectors).compute()
        if not isinstance(measurements, list):
            measurements = [measurements]
        step = ((P["scan_end"][0] - P["scan_start"][0]) / P["scan_pixels"][0],
                (P["scan_end"][1] - P["scan_start"][1]) / P["scan_pixels"][1])
        for j, m in enumerate(measurements, start=1):
            arr = np.asarray(m.array)
            if P["tds"] and arr.ndim > 2 + (P["exit_planes"] is not None):
                arr = arr.mean(0)                      # average over the frozen phonon configurations
            if arr.ndim == 2:
                arr = arr[None]
            arr = drop_entrance(arr, potential, 0)
            n = arr.shape[0]
            thicknesses = planes(potential, n)
            for t in range(n):
                name = f"detector{{j}}.nxs" if t == n - 1 else f"detector{{j}}_{{t}}.nxs"
                thick = thicknesses[t]
                write_nxs(os.path.join(P["folder"], name), arr[t], step[0], step[1], thick, "STEM image")
                print("written", name)
    elif P["mode"] == "CBED":
        probe = abtem.Probe(energy=energy, semiangle_cutoff=P["alpha_mrad"], **aberrations())
        probe.grid.match(potential)
        exit_waves = probe.multislice(potential, scan=abtem.CustomScan([P["scan_start"]])).compute()
        dp = exit_waves.diffraction_patterns(max_angle=None).compute()
        arr = np.asarray(dp.array)
        if P["tds"]:
            arr = arr.mean(0)
        arr = arr.reshape((-1,) + arr.shape[-2:])
        arr = drop_entrance(arr, potential, 0)
        dk = 1.0 / (np.array(potential.gpts) * np.array(potential.sampling))
        thicknesses = planes(potential, arr.shape[0])
        for t in range(arr.shape[0]):
            name = "diffAvg_1.nxs" if t == arr.shape[0] - 1 else f"diff_{{t}}.nxs"
            thick = thicknesses[t]
            write_nxs(os.path.join(P["folder"], name), arr[t], dk[0], dk[1], thick, "Diffraction Pattern",
                      diffraction=True)
            print("written", name)
    else:  # TEM: exit wave functions of a plane wave (images are formed later, e.g. with the QSTEM image simulation)
        wave = abtem.PlaneWave(energy=energy)
        wave.grid.match(potential)
        exit_waves = wave.multislice(potential).compute()
        arr = np.asarray(exit_waves.array)
        sx, sy = potential.sampling
        nplanes = len(np.atleast_1d(potential.exit_thicknesses)) if P["exit_planes"] else 1
        arr = arr.reshape((-1, nplanes) + arr.shape[-2:])
        arr = drop_entrance(arr, potential, 1)
        nplanes = arr.shape[1]
        thicknesses = planes(potential, nplanes)
        for c in range(arr.shape[0]):                  # frozen phonon configurations
            for t in range(nplanes):
                last = t == nplanes - 1
                name = (f"wave_{{c}}_{{t}}.nxs" if P["tds"] else f"wave_{{t}}.nxs") if not last else \
                       (f"wave_{{c}}.nxs" if P["tds"] else "wave.nxs")
                write_nxs(os.path.join(P["folder"], name), arr[c, t], sx, sy, thicknesses[t], "Wave Function")
        print(f"written {{arr.shape[0] * nplanes}} wave function(s)")


if __name__ == "__main__":
    main()
'''


def _fmt(a, digits=6):
    return json.dumps(np.round(np.asarray(a, float), digits).tolist())


def abtem_parameters(cfg: QstemConfig, st: Structure) -> dict:
    tx, ty, tz = cfg.tilts_rad()
    ab = {"C10": 10 * cfg.Defocus, "C12": 10 * cfg.AstigMag, "phi12": math.radians(cfg.AstigAngle),
          "C30": 1e7 * cfg.C3, "C50": 1e7 * cfg.C5}
    for n in range(3, 7):
        for m in range(1, 7):
            if abs(cfg.a[n][m]) > 0:
                ab[f"C{n - 1}{m}"] = float(cfg.a[n][m])
                ab[f"phi{n - 1}{m}"] = float(cfg.phi[n][m])
    if cfg.BoxMode:
        thickness = cfg.BoxZ
    else:
        thickness = float(np.linalg.norm(st.M[:, 2]) * cfg.NcellZ)
    total_slices = max(cfg.NsliceTot, 1)
    dz = cfg.SliceThickness if cfg.SliceThickness > 0 else thickness / total_slices
    exit_planes = int(cfg.SlicesBetweenOutputs) if 0 < cfg.SlicesBetweenOutputs < total_slices else None
    return {
        "mode": cfg.mode,
        "high_voltage_kV": cfg.HighVoltage,
        "alpha_mrad": cfg.alpha,
        "aberrations": ab,
        "sampling": (cfg.ProbeResolutionX, cfg.ProbeResolutionY),
        "slice_thickness": dz,
        "thickness": thickness,
        "exit_planes": exit_planes,
        "potential3D": True,
        "periodic_xy": True,  # abTEM uses periodic boundary conditions
        "tds": bool(cfg.TDS),
        "tds_runs": int(cfg.TDSruns),
        "temperature_K": cfg.Temperature,
        "ncells": (int(cfg.NcellX), int(cfg.NcellY), int(cfg.NcellZ)),
        "box": (cfg.BoxX, cfg.BoxY, cfg.BoxZ) if cfg.BoxMode else None,
        "tilt_rad": (tx, ty, tz),
        "offset_xy": (cfg.PotentialOffsetX, cfg.PotentialOffsetY),
        "scan_start": (cfg.Xstart, cfg.Ystart),
        "scan_end": (cfg.Xstop if cfg.modeNum == 1 else cfg.Xstart + 1e-3,
                     cfg.Ystop if cfg.modeNum == 1 else cfg.Ystart + 1e-3),
        "scan_pixels": (int(cfg.Xpixels), int(cfg.Ypixels)),
        "detectors": [list(map(float, d)) for d in cfg.Detectors],
        "folder": cfg.OutputFolder + "_abtem",
    }


def write_abtem_script(cfg: QstemConfig, st: Structure, file_name: str) -> str:
    """Write the abTEM script for this configuration and model; returns the file name."""
    p = abtem_parameters(cfg, st)
    qsc_name = os.path.splitext(os.path.basename(file_name))[0].replace("_abtem", "") + ".qsc"
    qsc = write_qsc(cfg).replace('"""', "'''")
    text = TEMPLATE.format(
        version=__version__, date=_dt.date.today().isoformat(), mode=cfg.mode,
        model=os.path.basename(cfg.posFileName) or st.name, qsc_name=qsc_name, folder=p["folder"],
        params=json.dumps(p, indent=4).replace("null", "None").replace("true", "True").replace("false", "False"),
        cell=_fmt(st.M), frac=_fmt(st.frac), z=json.dumps([int(z) for z in st.Z]), b=_fmt(st.B, 4),
        occ=_fmt(st.occ, 4), qsc=qsc)
    with open(file_name, "w", encoding="utf-8") as f:
        f.write(text)
    try:
        os.chmod(file_name, 0o755)
    except OSError:
        pass
    return file_name


__all__ = ["write_abtem_script", "abtem_parameters", "ELEMENTS"]
